#include "bgzf.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <stdexcept>
#include <sys/stat.h>
#include <unistd.h>

namespace haploloom {
namespace {

class BitReader {
public:
    BitReader(const uint8_t* data, size_t len) : data_(data), len_(len) {}

    void ensure(int n) {
        while (nbits_ < n && pos_ < len_) {
            buf_ |= static_cast<uint64_t>(data_[pos_++]) << nbits_;
            nbits_ += 8;
        }
    }

    uint32_t peek(int n) {
        ensure(n);
        if (nbits_ < n) {
            // Allow peek past end only if caller checks availability; actual read checks.
            return static_cast<uint32_t>(buf_ & ((uint64_t{1} << n) - 1));
        }
        return static_cast<uint32_t>(buf_ & ((uint64_t{1} << n) - 1));
    }

    void drop(int n) {
        if (nbits_ < n) {
            throw std::runtime_error("DEFLATE: unexpected end of bitstream");
        }
        buf_ >>= n;
        nbits_ -= n;
    }

    uint32_t read_bits(int n) {
        if (n == 0) return 0;
        ensure(n);
        if (nbits_ < n) {
            throw std::runtime_error("DEFLATE: unexpected end of bitstream");
        }
        uint32_t v = static_cast<uint32_t>(buf_ & ((uint64_t{1} << n) - 1));
        buf_ >>= n;
        nbits_ -= n;
        return v;
    }

    void align_byte() {
        int rem = nbits_ & 7;
        if (rem) {
            buf_ >>= rem;
            nbits_ -= rem;
        }
    }

    void read_bytes(uint8_t* dst, size_t n) {
        align_byte();
        while (n > 0 && nbits_ >= 8) {
            *dst++ = static_cast<uint8_t>(buf_ & 0xFF);
            buf_ >>= 8;
            nbits_ -= 8;
            --n;
        }
        if (pos_ + n > len_) {
            throw std::runtime_error("DEFLATE: truncated stored block");
        }
        if (n > 0) {
            std::memcpy(dst, data_ + pos_, n);
            pos_ += n;
        }
    }

private:
    const uint8_t* data_;
    size_t len_;
    size_t pos_ = 0;
    uint64_t buf_ = 0;
    int nbits_ = 0;
};

static constexpr int MAX_BITS = 15;
static constexpr int FAST_BITS = 9;
static constexpr int FAST_SIZE = 1 << FAST_BITS;

// Reverses the bottom `len` bits of `code`.
uint32_t bit_reverse(uint32_t code, int len) {
    uint32_t r = 0;
    for (int i = 0; i < len; ++i) {
        r = (r << 1) | (code & 1u);
        code >>= 1;
    }
    return r;
}

struct HuffmanTable {
    // Fast lookup for codes of length <= FAST_BITS:
    // entry = (symbol << 4) | bitlen; 0 means slow path or invalid.
    uint32_t fast[FAST_SIZE]{};
    // Canonical decode arrays for codes > FAST_BITS.
    int count[MAX_BITS + 1]{};
    int offset[MAX_BITS + 1]{};
    int max_len = 0;
    uint16_t symbols[320]{};

    void build(const uint8_t* lengths, int nsyms) {
        std::memset(fast, 0, sizeof(fast));
        std::memset(count, 0, sizeof(count));
        max_len = 0;
        for (int i = 0; i < nsyms; ++i) {
            int l = lengths[i];
            if (l < 0 || l > MAX_BITS) {
                throw std::runtime_error("DEFLATE: invalid Huffman code length");
            }
            if (l > 0) {
                ++count[l];
                if (l > max_len) max_len = l;
            }
        }
        if (max_len == 0) return;

        // Check oversubscribed tree.
        int left = 1;
        for (int l = 1; l <= MAX_BITS; ++l) {
            left <<= 1;
            left -= count[l];
            if (left < 0) {
                throw std::runtime_error("DEFLATE: oversubscribed Huffman tree");
            }
        }

        int off = 0;
        offset[1] = 0;
        for (int l = 1; l < MAX_BITS; ++l) {
            off += count[l];
            offset[l + 1] = off;
        }

        int next_code[MAX_BITS + 1]{};
        int code = 0;
        for (int l = 1; l <= MAX_BITS; ++l) {
            code = (code + count[l - 1]) << 1;
            next_code[l] = code;
        }

        int cur_off[MAX_BITS + 1];
        std::memcpy(cur_off, offset, sizeof(cur_off));

        for (int sym = 0; sym < nsyms; ++sym) {
            int l = lengths[sym];
            if (l == 0) continue;
            uint32_t c = static_cast<uint32_t>(next_code[l]++);
            symbols[cur_off[l]++] = static_cast<uint16_t>(sym);
            if (l <= FAST_BITS) {
                uint32_t rev = bit_reverse(c, l);
                uint32_t entry = (static_cast<uint32_t>(sym) << 4) | static_cast<uint32_t>(l);
                uint32_t step = uint32_t{1} << l;
                for (uint32_t idx = rev; idx < FAST_SIZE; idx += step) {
                    fast[idx] = entry;
                }
            }
        }
    }

    int decode(BitReader& br) const {
        if (max_len == 0) {
            throw std::runtime_error("DEFLATE: empty Huffman tree");
        }
        uint32_t bits = br.peek(FAST_BITS);
        uint32_t entry = fast[bits];
        if (entry != 0) {
            int len = static_cast<int>(entry & 0xF);
            br.drop(len);
            return static_cast<int>(entry >> 4);
        }
        // Slow canonical path for lengths > FAST_BITS.
        int code = 0;
        int first = 0;
        for (int l = 1; l <= max_len; ++l) {
            code |= static_cast<int>(br.read_bits(1));
            int c = count[l];
            if (code - c < first) {
                return symbols[offset[l] + (code - first)];
            }
            first += c;
            first <<= 1;
            code <<= 1;
        }
        throw std::runtime_error("DEFLATE: invalid Huffman symbol");
    }
};

static const HuffmanTable& fixed_litlen_table() {
    static const HuffmanTable tbl = []() {
        uint8_t lens[288];
        for (int i = 0; i <= 143; ++i) lens[i] = 8;
        for (int i = 144; i <= 255; ++i) lens[i] = 9;
        for (int i = 256; i <= 279; ++i) lens[i] = 7;
        for (int i = 280; i <= 287; ++i) lens[i] = 8;
        HuffmanTable t;
        t.build(lens, 288);
        return t;
    }();
    return tbl;
}

static const HuffmanTable& fixed_dist_table() {
    static const HuffmanTable tbl = []() {
        uint8_t lens[32];
        for (int i = 0; i < 32; ++i) lens[i] = 5;
        HuffmanTable t;
        t.build(lens, 32);
        return t;
    }();
    return tbl;
}

static constexpr uint16_t LEN_BASE[29] = {
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31,
    35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258
};
static constexpr uint8_t LEN_EXTRA[29] = {
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2,
    3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0
};
static constexpr uint16_t DIST_BASE[30] = {
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193,
    257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577
};
static constexpr uint8_t DIST_EXTRA[30] = {
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6,
    7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13
};
static constexpr uint8_t CL_ORDER[19] = {
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
};

void pread_exact(int fd, void* dst, size_t n, uint64_t offset) {
    uint8_t* p = static_cast<uint8_t*>(dst);
    size_t done = 0;
    while (done < n) {
        ssize_t r = ::pread(fd, p + done, n - done, static_cast<off_t>(offset + done));
        if (r < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error("BGZF: pread failed");
        }
        if (r == 0) {
            throw std::runtime_error("BGZF: unexpected EOF during pread");
        }
        done += static_cast<size_t>(r);
    }
}

uint16_t get_u16(const uint8_t* p) {
    return static_cast<uint16_t>(p[0]) | (static_cast<uint16_t>(p[1]) << 8);
}

uint32_t get_u32(const uint8_t* p) {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}

} // namespace

void inflate_deflate(const uint8_t* src, size_t src_len, std::vector<uint8_t>& dst) {
    dst.clear();
    BitReader br(src, src_len);
    HuffmanTable dyn_litlen;
    HuffmanTable dyn_dist;

    for (;;) {
        uint32_t bfinal = br.read_bits(1);
        uint32_t btype = br.read_bits(2);
        if (btype == 0) {
            uint8_t hdr[4];
            br.read_bytes(hdr, 4);
            uint16_t len = get_u16(hdr);
            uint16_t nlen = get_u16(hdr + 2);
            if (static_cast<uint16_t>(len ^ 0xFFFFu) != nlen) {
                throw std::runtime_error("DEFLATE: invalid stored block length");
            }
            size_t old_sz = dst.size();
            if (old_sz + len > 1u << 24) {
                throw std::runtime_error("DEFLATE: output block exceeds limit");
            }
            dst.resize(old_sz + len);
            if (len > 0) br.read_bytes(dst.data() + old_sz, len);
        } else if (btype == 1 || btype == 2) {
            const HuffmanTable* lt = nullptr;
            const HuffmanTable* dt = nullptr;
            if (btype == 1) {
                lt = &fixed_litlen_table();
                dt = &fixed_dist_table();
            } else {
                int hlit = static_cast<int>(br.read_bits(5)) + 257;
                int hdist = static_cast<int>(br.read_bits(5)) + 1;
                int hclen = static_cast<int>(br.read_bits(4)) + 4;
                if (hlit > 286 || hdist > 30) {
                    throw std::runtime_error("DEFLATE: invalid dynamic code counts");
                }
                uint8_t cl_lens[19]{};
                for (int i = 0; i < hclen; ++i) {
                    cl_lens[CL_ORDER[i]] = static_cast<uint8_t>(br.read_bits(3));
                }
                HuffmanTable cl_tbl;
                cl_tbl.build(cl_lens, 19);

                uint8_t lens[320]{};
                int total = hlit + hdist;
                int idx = 0;
                while (idx < total) {
                    int sym = cl_tbl.decode(br);
                    if (sym < 16) {
                        lens[idx++] = static_cast<uint8_t>(sym);
                    } else if (sym == 16) {
                        if (idx == 0) {
                            throw std::runtime_error("DEFLATE: repeat code 16 at start");
                        }
                        int rep = static_cast<int>(br.read_bits(2)) + 3;
                        uint8_t prev = lens[idx - 1];
                        if (idx + rep > total) {
                            throw std::runtime_error("DEFLATE: code length overflow");
                        }
                        for (int r = 0; r < rep; ++r) lens[idx++] = prev;
                    } else if (sym == 17) {
                        int rep = static_cast<int>(br.read_bits(3)) + 3;
                        if (idx + rep > total) {
                            throw std::runtime_error("DEFLATE: code length overflow");
                        }
                        for (int r = 0; r < rep; ++r) lens[idx++] = 0;
                    } else if (sym == 18) {
                        int rep = static_cast<int>(br.read_bits(7)) + 11;
                        if (idx + rep > total) {
                            throw std::runtime_error("DEFLATE: code length overflow");
                        }
                        for (int r = 0; r < rep; ++r) lens[idx++] = 0;
                    } else {
                        throw std::runtime_error("DEFLATE: invalid code-length symbol");
                    }
                }
                if (lens[256] == 0) {
                    throw std::runtime_error("DEFLATE: missing end-of-block symbol");
                }
                dyn_litlen.build(lens, hlit);
                dyn_dist.build(lens + hlit, hdist);
                lt = &dyn_litlen;
                dt = &dyn_dist;
            }

            for (;;) {
                int sym = lt->decode(br);
                if (sym < 256) {
                    dst.push_back(static_cast<uint8_t>(sym));
                } else if (sym == 256) {
                    break;
                } else {
                    int li = sym - 257;
                    if (li >= 29) {
                        throw std::runtime_error("DEFLATE: invalid length symbol");
                    }
                    uint32_t length = LEN_BASE[li] + br.read_bits(LEN_EXTRA[li]);
                    int di = dt->decode(br);
                    if (di >= 30) {
                        throw std::runtime_error("DEFLATE: invalid distance symbol");
                    }
                    uint32_t dist = DIST_BASE[di] + br.read_bits(DIST_EXTRA[di]);
                    if (dist == 0 || dist > dst.size()) {
                        throw std::runtime_error("DEFLATE: invalid back-reference distance");
                    }
                    size_t old_sz = dst.size();
                    if (old_sz + length > 1u << 24) {
                        throw std::runtime_error("DEFLATE: output block exceeds limit");
                    }
                    dst.resize(old_sz + length);
                    uint8_t* out = dst.data() + old_sz;
                    const uint8_t* from = out - dist;
                    if (dist >= length) {
                        std::memcpy(out, from, length);
                    } else {
                        for (uint32_t k = 0; k < length; ++k) {
                            out[k] = from[k];
                        }
                    }
                }
            }
        } else {
            throw std::runtime_error("DEFLATE: reserved block type 3");
        }
        if (bfinal) break;
    }
}

BgzfFile::BgzfFile(const std::string& path) {
    fd_ = ::open(path.c_str(), O_RDONLY);
    if (fd_ < 0) {
        throw std::runtime_error("Failed to open BAM file: " + path);
    }
    struct stat st{};
    if (::fstat(fd_, &st) != 0) {
        ::close(fd_);
        fd_ = -1;
        throw std::runtime_error("Failed to stat BAM file: " + path);
    }
    file_size_ = static_cast<uint64_t>(st.st_size);
}

BgzfFile::~BgzfFile() {
    if (fd_ >= 0) ::close(fd_);
}

BgzfReader::BgzfReader(const BgzfFile& file) : file_(file) {
    raw_buf_.reserve(65536);
    block_buf_.reserve(65536);
}

void BgzfReader::seek(uint64_t virtual_offset) {
    uint64_t coff = virtual_offset >> 16;
    size_t uoff = static_cast<size_t>(virtual_offset & 0xFFFFu);
    eof_ = false;
    if (!block_buf_.empty() && coff == cur_coffset_ && uoff <= block_buf_.size()) {
        cur_uoffset_ = uoff;
        return;
    }
    if (!load_next_block(coff)) {
        if (uoff != 0) {
            throw std::runtime_error("BGZF: seek past EOF");
        }
        eof_ = true;
        return;
    }
    if (uoff > block_buf_.size()) {
        throw std::runtime_error("BGZF: invalid uncompressed offset in seek");
    }
    cur_uoffset_ = uoff;
}

bool BgzfReader::load_next_block(uint64_t coffset) {
    if (coffset >= file_.file_size()) {
        block_buf_.clear();
        cur_coffset_ = coffset;
        next_coffset_ = coffset;
        cur_uoffset_ = 0;
        eof_ = true;
        return false;
    }
    if (coffset + 12 > file_.file_size()) {
        throw std::runtime_error("BGZF: truncated header at offset");
    }
    uint8_t hdr[12];
    pread_exact(file_.fd(), hdr, 12, coffset);
    if (hdr[0] != 31 || hdr[1] != 139 || hdr[2] != 8 || (hdr[3] & 4) == 0) {
        throw std::runtime_error("BGZF: invalid gzip/BGZF block header");
    }
    uint16_t xlen = get_u16(hdr + 10);
    if (coffset + 12 + xlen + 8 > file_.file_size()) {
        throw std::runtime_error("BGZF: truncated extra header");
    }
    uint8_t extra[65536];
    pread_exact(file_.fd(), extra, xlen, coffset + 12);
    bool found_bc = false;
    uint16_t bsize = 0;
    size_t pos = 0;
    while (pos + 4 <= xlen) {
        uint8_t si1 = extra[pos];
        uint8_t si2 = extra[pos + 1];
        uint16_t slen = get_u16(extra + pos + 2);
        pos += 4;
        if (pos + slen > xlen) break;
        if (si1 == 'B' && si2 == 'C' && slen == 2) {
            bsize = get_u16(extra + pos);
            found_bc = true;
            break;
        }
        pos += slen;
    }
    if (!found_bc) {
        throw std::runtime_error("BGZF: missing BC subfield");
    }
    size_t total_len = static_cast<size_t>(bsize) + 1;
    if (total_len < static_cast<size_t>(12 + xlen + 8) || coffset + total_len > file_.file_size()) {
        throw std::runtime_error("BGZF: invalid BSIZE");
    }
    size_t data_off = 12 + xlen;
    size_t data_len = total_len - data_off - 8;
    raw_buf_.resize(data_len + 8);
    pread_exact(file_.fd(), raw_buf_.data(), data_len + 8, coffset + data_off);
    uint32_t isize = get_u32(raw_buf_.data() + data_len + 4);

    block_buf_.reserve(std::max<size_t>(isize, 65536));
    inflate_deflate(raw_buf_.data(), data_len, block_buf_);
    if (static_cast<uint32_t>(block_buf_.size()) != isize) {
        throw std::runtime_error("BGZF: decompressed size mismatch");
    }

    cur_coffset_ = coffset;
    next_coffset_ = coffset + total_len;
    cur_uoffset_ = 0;
    return true;
}

bool BgzfReader::read_exact(void* dst, size_t n) {
    if (n == 0) return true;
    uint8_t* out = static_cast<uint8_t*>(dst);
    size_t rem = n;
    while (rem > 0) {
        while (cur_uoffset_ >= block_buf_.size()) {
            if (eof_ || !load_next_block(next_coffset_)) {
                if (rem == n) return false;
                throw std::runtime_error("BGZF: unexpected EOF mid-record");
            }
        }
        size_t avail = block_buf_.size() - cur_uoffset_;
        size_t take = std::min(rem, avail);
        std::memcpy(out, block_buf_.data() + cur_uoffset_, take);
        out += take;
        cur_uoffset_ += take;
        rem -= take;
    }
    return true;
}

} // namespace haploloom
