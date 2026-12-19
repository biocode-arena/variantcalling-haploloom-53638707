#include "bam.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <sstream>
#include <stdexcept>

namespace haploloom {
namespace {

static uint16_t get_u16(const uint8_t* p) {
    return static_cast<uint16_t>(p[0]) | (static_cast<uint16_t>(p[1]) << 8);
}
static uint32_t get_u32(const uint8_t* p) {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}
static int32_t get_i32(const uint8_t* p) {
    uint32_t u = get_u32(p);
    int32_t v;
    std::memcpy(&v, &u, sizeof(v));
    return v;
}

static std::string to_upper(std::string s) {
    for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}

static std::string find_bai_path(const std::string& bam_path) {
    std::string p1 = bam_path + ".bai";
    if (FILE* f = std::fopen(p1.c_str(), "rb")) {
        std::fclose(f);
        return p1;
    }
    if (bam_path.size() > 4 && bam_path.compare(bam_path.size() - 4, 4, ".bam") == 0) {
        std::string p2 = bam_path.substr(0, bam_path.size() - 4) + ".bai";
        if (FILE* f = std::fopen(p2.c_str(), "rb")) {
            std::fclose(f);
            return p2;
        }
    }
    throw std::runtime_error("Missing adjacent BAM index (.bai) for: " + bam_path);
}

static void fread_exact(FILE* fp, void* dst, size_t n) {
    if (n == 0) return;
    if (std::fread(dst, 1, n, fp) != n) {
        throw std::runtime_error("Truncated BAI index file");
    }
}

static std::vector<uint32_t> reg2bins(int32_t beg, int32_t end) {
    std::vector<uint32_t> bins;
    if (beg >= end) return bins;
    uint32_t ubeg = static_cast<uint32_t>(std::max<int32_t>(0, beg));
    uint32_t uend = static_cast<uint32_t>(end - 1);
    bins.push_back(0);
    for (uint32_t k = 1 + (ubeg >> 26); k <= 1 + (uend >> 26); ++k) bins.push_back(k);
    for (uint32_t k = 9 + (ubeg >> 23); k <= 9 + (uend >> 23); ++k) bins.push_back(k);
    for (uint32_t k = 73 + (ubeg >> 20); k <= 73 + (uend >> 20); ++k) bins.push_back(k);
    for (uint32_t k = 585 + (ubeg >> 17); k <= 585 + (uend >> 17); ++k) bins.push_back(k);
    for (uint32_t k = 4681 + (ubeg >> 14); k <= 4681 + (uend >> 14); ++k) bins.push_back(k);
    return bins;
}

static bool valid_vcf_sample(const std::string& s) {
    if (s.empty()) return false;
    for (unsigned char c : s) {
        if (c <= 32 || c == 127) return false;
    }
    return true;
}

static void parse_header_rg(const std::string& header_text, Platform& out_platform, std::string& out_sample) {
    int n_with_pl = 0;
    int n_without_pl = 0;
    std::string common_pl;
    std::vector<std::string> samples;

    std::istringstream lines(header_text);
    std::string line;
    while (std::getline(lines, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.size() < 3 || line.compare(0, 3, "@RG") != 0) continue;
        if (line.size() > 3 && line[3] != '\t') continue;

        bool has_pl = false;
        std::string pl_val;
        std::string sm_val;
        size_t pos = 4;
        while (pos <= line.size()) {
            size_t tab = line.find('\t', pos);
            std::string tok = (tab == std::string::npos) ? line.substr(pos) : line.substr(pos, tab - pos);
            if (tok.size() >= 3 && tok[2] == ':') {
                std::string tag = tok.substr(0, 2);
                std::string val = tok.substr(3);
                if (tag == "PL") {
                    if (!val.empty()) {
                        has_pl = true;
                        pl_val = to_upper(val);
                    }
                } else if (tag == "SM") {
                    if (!val.empty()) sm_val = val;
                }
            }
            if (tab == std::string::npos) break;
            pos = tab + 1;
        }
        if (has_pl) {
            ++n_with_pl;
            if (common_pl.empty()) {
                common_pl = pl_val;
            } else if (common_pl != pl_val) {
                throw std::runtime_error("Conflicting @RG PL declarations: '" + common_pl + "' vs '" + pl_val + "'");
            }
        } else {
            ++n_without_pl;
        }
        if (!sm_val.empty()) samples.push_back(sm_val);
    }

    if (n_with_pl == 0) {
        out_platform = Platform::ILLUMINA;
    } else if (n_without_pl > 0) {
        throw std::runtime_error("Some @RG lines declare PL while others omit PL");
    } else if (common_pl == "ILLUMINA") {
        out_platform = Platform::ILLUMINA;
    } else {
        throw std::runtime_error("Unsupported @RG PL platform: '" + common_pl + "' (supported: ILLUMINA)");
    }

    // Use SM if unique and VCF-safe.
    std::sort(samples.begin(), samples.end());
    samples.erase(std::unique(samples.begin(), samples.end()), samples.end());
    if (samples.size() == 1 && valid_vcf_sample(samples[0])) {
        out_sample = samples[0];
    } else {
        out_sample = "SAMPLE";
    }
}

static const char SEQ_DECODE[16] = {
    'N', 'A', 'C', 'N', 'G', 'N', 'N', 'N',
    'T', 'N', 'N', 'N', 'N', 'N', 'N', 'N'
};
static const char CIGAR_OPS[10] = "MIDNSHP=X";

} // namespace

BamHeader read_bam_header(const BgzfFile& file) {
    BgzfReader reader(file);
    reader.seek(0);

    uint8_t magic[4];
    if (!reader.read_exact(magic, 4) || std::memcmp(magic, "BAM\1", 4) != 0) {
        throw std::runtime_error("Invalid BAM magic header");
    }
    uint8_t u32buf[4];
    if (!reader.read_exact(u32buf, 4)) throw std::runtime_error("Truncated BAM l_text");
    uint32_t l_text = get_u32(u32buf);

    BamHeader hdr;
    if (l_text > 0) {
        hdr.text.resize(l_text);
        if (!reader.read_exact(hdr.text.data(), l_text)) {
            throw std::runtime_error("Truncated BAM header text");
        }
        while (!hdr.text.empty() && hdr.text.back() == '\0') hdr.text.pop_back();
    }
    parse_header_rg(hdr.text, hdr.platform, hdr.sample_name);

    if (!reader.read_exact(u32buf, 4)) throw std::runtime_error("Truncated BAM n_ref");
    int32_t n_ref = get_i32(u32buf);
    if (n_ref < 0 || n_ref > 10000000) throw std::runtime_error("Invalid BAM n_ref");
    hdr.ref_names.reserve(static_cast<size_t>(n_ref));
    hdr.ref_lengths.reserve(static_cast<size_t>(n_ref));

    for (int32_t i = 0; i < n_ref; ++i) {
        if (!reader.read_exact(u32buf, 4)) throw std::runtime_error("Truncated BAM l_name");
        uint32_t l_name = get_u32(u32buf);
        if (l_name == 0 || l_name > 65536) throw std::runtime_error("Invalid BAM ref l_name");
        std::string name(l_name, '\0');
        if (!reader.read_exact(name.data(), l_name)) throw std::runtime_error("Truncated BAM ref name");
        while (!name.empty() && name.back() == '\0') name.pop_back();
        if (!reader.read_exact(u32buf, 4)) throw std::runtime_error("Truncated BAM l_ref");
        int32_t l_ref = get_i32(u32buf);
        hdr.ref_to_tid[name] = i;
        hdr.ref_names.push_back(std::move(name));
        hdr.ref_lengths.push_back(l_ref);
    }
    return hdr;
}

BamIndex::BamIndex(const std::string& bam_path, int32_t target_tid) : target_tid_(target_tid) {
    std::string bai_path = find_bai_path(bam_path);
    FILE* fp = std::fopen(bai_path.c_str(), "rb");
    if (!fp) {
        throw std::runtime_error("Failed to open BAI index: " + bai_path);
    }
    try {
        uint8_t magic[4];
        fread_exact(fp, magic, 4);
        if (std::memcmp(magic, "BAI\1", 4) != 0) {
            throw std::runtime_error("Invalid BAI magic header in: " + bai_path);
        }
        uint8_t buf[16];
        fread_exact(fp, buf, 4);
        int32_t n_ref = get_i32(buf);
        if (n_ref < 0 || target_tid >= n_ref) {
            throw std::runtime_error("Target contig tid out of range in BAI index");
        }
        for (int32_t r = 0; r <= target_tid; ++r) {
            fread_exact(fp, buf, 4);
            int32_t n_bin = get_i32(buf);
            if (n_bin < 0) throw std::runtime_error("Invalid n_bin in BAI");
            for (int32_t b = 0; b < n_bin; ++b) {
                fread_exact(fp, buf, 8);
                uint32_t bin_id = get_u32(buf);
                int32_t n_chunk = get_i32(buf + 4);
                if (n_chunk < 0) throw std::runtime_error("Invalid n_chunk in BAI");
                if (r == target_tid && bin_id != 37450u) {
                    std::vector<BaiChunk> chunks(static_cast<size_t>(n_chunk));
                    for (int32_t c = 0; c < n_chunk; ++c) {
                        fread_exact(fp, buf, 16);
                        uint64_t beg = static_cast<uint64_t>(get_u32(buf)) |
                                       (static_cast<uint64_t>(get_u32(buf + 4)) << 32);
                        uint64_t end = static_cast<uint64_t>(get_u32(buf + 8)) |
                                       (static_cast<uint64_t>(get_u32(buf + 12)) << 32);
                        chunks[static_cast<size_t>(c)] = BaiChunk{beg, end};
                    }
                    ref_idx_.bins[bin_id] = std::move(chunks);
                } else {
                    if (fseeko(fp, static_cast<off_t>(n_chunk) * 16, SEEK_CUR) != 0) {
                        throw std::runtime_error("Failed to skip BAI chunks");
                    }
                }
            }
            fread_exact(fp, buf, 4);
            int32_t n_intv = get_i32(buf);
            if (n_intv < 0) throw std::runtime_error("Invalid n_intv in BAI");
            if (r == target_tid) {
                ref_idx_.linear.resize(static_cast<size_t>(n_intv));
                for (int32_t i = 0; i < n_intv; ++i) {
                    fread_exact(fp, buf, 8);
                    ref_idx_.linear[static_cast<size_t>(i)] =
                        static_cast<uint64_t>(get_u32(buf)) |
                        (static_cast<uint64_t>(get_u32(buf + 4)) << 32);
                }
            } else {
                if (fseeko(fp, static_cast<off_t>(n_intv) * 8, SEEK_CUR) != 0) {
                    throw std::runtime_error("Failed to skip BAI linear index");
                }
            }
        }
    } catch (...) {
        std::fclose(fp);
        throw;
    }
    std::fclose(fp);
}

std::vector<BaiChunk> BamIndex::query(int32_t beg_0, int32_t end_0) const {
    if (beg_0 < 0) beg_0 = 0;
    if (end_0 <= beg_0) return {};

    uint64_t min_off = 0;
    if (!ref_idx_.linear.empty()) {
        size_t idx = static_cast<size_t>(beg_0 >> 14);
        if (idx < ref_idx_.linear.size()) {
            min_off = ref_idx_.linear[idx];
        } else {
            min_off = ref_idx_.linear.back();
        }
    }

    std::vector<BaiChunk> raw;
    for (uint32_t bin_id : reg2bins(beg_0, end_0)) {
        auto it = ref_idx_.bins.find(bin_id);
        if (it == ref_idx_.bins.end()) continue;
        for (const BaiChunk& c : it->second) {
            if (c.end > min_off && c.end > c.beg) {
                raw.push_back(c);
            }
        }
    }
    if (raw.empty()) return {};

    std::sort(raw.begin(), raw.end(), [](const BaiChunk& a, const BaiChunk& b) {
        if (a.beg != b.beg) return a.beg < b.beg;
        return a.end < b.end;
    });

    std::vector<BaiChunk> merged;
    merged.push_back(raw[0]);
    for (size_t i = 1; i < raw.size(); ++i) {
        if (raw[i].beg <= merged.back().end) {
            if (raw[i].end > merged.back().end) merged.back().end = raw[i].end;
        } else {
            merged.push_back(raw[i]);
        }
    }
    return merged;
}

void fetch_bam_region(
    const BgzfFile& file,
    const BamIndex& index,
    int32_t target_tid,
    int32_t beg_0,
    int32_t end_0,
    const std::string& ref_seq,
    const CallerConfig& cfg,
    std::vector<ReadRecord>& out_reads) {
    out_reads.clear();
    if (beg_0 < 0) beg_0 = 0;
    if (end_0 > static_cast<int32_t>(ref_seq.size())) end_0 = static_cast<int32_t>(ref_seq.size());
    if (end_0 <= beg_0) return;

    auto chunks = index.query(beg_0, end_0);
    if (chunks.empty()) return;

    BgzfReader reader(file);
    std::vector<uint8_t> rec;
    rec.reserve(4096);

    uint16_t skip_flags = 0x4u | 0x100u | 0x200u | 0x400u;
    if (!cfg.include_supplementary) skip_flags |= 0x800u;

    // Protect memory against extreme centromeric/satellite pileup spikes (> 1000x local depth).
    const int32_t bin_sz = 1000;
    const size_t n_bins = static_cast<size_t>((end_0 - beg_0 + bin_sz - 1) / bin_sz);
    std::vector<uint32_t> bin_reads(n_bins, 0);
    const uint32_t max_reads_per_kb = 2500; // ~375x for 150bp reads; keeps normal WGS untouched

    for (const BaiChunk& chunk : chunks) {
        reader.seek(chunk.beg);
        while (reader.tell() < chunk.end) {
            uint8_t sz_buf[4];
            if (!reader.read_exact(sz_buf, 4)) break;
            uint32_t block_size = get_u32(sz_buf);
            if (block_size < 32) {
                throw std::runtime_error("Corrupt BAM record with block_size < 32");
            }
            rec.resize(block_size);
            if (!reader.read_exact(rec.data(), block_size)) {
                throw std::runtime_error("Truncated BAM record");
            }

            int32_t ref_id = get_i32(rec.data() + 0);
            int32_t pos = get_i32(rec.data() + 4);
            if (ref_id != target_tid) {
                if (ref_id > target_tid || ref_id < 0) break;
                continue;
            }
            if (pos >= end_0) break;
            if (pos < 0) continue;

            uint8_t l_read_name = rec[8];
            uint8_t mapq = rec[9];
            uint16_t n_cigar_op = get_u16(rec.data() + 12);
            uint16_t flag = get_u16(rec.data() + 14);
            int32_t l_seq = get_i32(rec.data() + 16);
            int32_t next_ref_id = get_i32(rec.data() + 20);
            int32_t next_pos = get_i32(rec.data() + 24);
            int32_t tlen = get_i32(rec.data() + 28);

            if ((flag & skip_flags) != 0) continue;
            if (mapq < cfg.min_mapq) continue;
            if (l_seq <= 0 || n_cigar_op == 0) continue;

            size_t cigar_off = 32 + static_cast<size_t>(l_read_name);
            size_t seq_off = cigar_off + static_cast<size_t>(n_cigar_op) * 4;
            size_t seq_bytes = (static_cast<size_t>(l_seq) + 1) / 2;
            size_t qual_off = seq_off + seq_bytes;
            if (qual_off + static_cast<size_t>(l_seq) > block_size) {
                throw std::runtime_error("Corrupt BAM record lengths");
            }

            int32_t ref_span = 0;
            for (uint16_t i = 0; i < n_cigar_op; ++i) {
                uint32_t c = get_u32(rec.data() + cigar_off + i * 4);
                uint32_t op = c & 0xFu;
                uint32_t len = c >> 4;
                if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) {
                    ref_span += static_cast<int32_t>(len);
                }
            }
            int32_t ref_end = pos + ref_span;
            if (ref_end <= beg_0 || ref_span == 0) continue;

            size_t b_idx = static_cast<size_t>(std::clamp((pos - beg_0) / bin_sz, 0, static_cast<int32_t>(n_bins) - 1));
            if (bin_reads[b_idx] >= max_reads_per_kb) continue;
            ++bin_reads[b_idx];

            ReadRecord r;
            r.ref_start = pos;
            r.ref_end = ref_end;
            r.mate_tid = next_ref_id;
            r.mate_pos = next_pos;
            r.tlen = tlen;
            r.flag = flag;
            r.mapq = mapq;
            r.is_rev = (flag & 0x10u) != 0;
            r.is_paired = (flag & 0x1u) != 0;
            r.is_read1 = (flag & 0x40u) != 0;

            size_t qn_len = (l_read_name > 0 && rec[32 + l_read_name - 1] == '\0')
                ? static_cast<size_t>(l_read_name - 1)
                : static_cast<size_t>(l_read_name);
            r.qname.assign(reinterpret_cast<const char*>(rec.data() + 32), qn_len);

            r.cigar.reserve(n_cigar_op);
            for (uint16_t i = 0; i < n_cigar_op; ++i) {
                uint32_t c = get_u32(rec.data() + cigar_off + i * 4);
                uint32_t op = c & 0xFu;
                uint32_t len = c >> 4;
                if (op >= 9 || len == 0) continue;
                r.cigar.push_back(CigarOp{CIGAR_OPS[op], len});
            }

            r.seq.resize(static_cast<size_t>(l_seq));
            bool has_eq = false;
            const uint8_t* sp = rec.data() + seq_off;
            for (int32_t i = 0; i < l_seq; ++i) {
                uint8_t code = (i & 1) == 0 ? (sp[i >> 1] >> 4) : (sp[i >> 1] & 0xFu);
                if (code == 0) has_eq = true;
                r.seq[static_cast<size_t>(i)] = SEQ_DECODE[code];
            }
            if (has_eq) {
                int32_t rp = pos;
                int32_t qp = 0;
                for (const CigarOp& co : r.cigar) {
                    if (co.op == 'M' || co.op == '=' || co.op == 'X') {
                        for (uint32_t k = 0; k < co.len; ++k) {
                            if (qp < l_seq && r.seq[qp] == 'N') {
                                uint8_t code = (qp & 1) == 0 ? (sp[qp >> 1] >> 4) : (sp[qp >> 1] & 0xFu);
                                if (code == 0 && rp >= 0 && rp < static_cast<int32_t>(ref_seq.size())) {
                                    r.seq[qp] = ref_seq[rp];
                                }
                            }
                            ++rp;
                            ++qp;
                        }
                    } else if (co.op == 'I' || co.op == 'S') {
                        qp += static_cast<int32_t>(co.len);
                    } else if (co.op == 'D' || co.op == 'N') {
                        rp += static_cast<int32_t>(co.len);
                    }
                }
            }

            const uint8_t* qp_ptr = rec.data() + qual_off;
            r.qual.resize(static_cast<size_t>(l_seq));
            bool all_missing = true;
            for (int32_t i = 0; i < l_seq; ++i) {
                uint8_t q = qp_ptr[i];
                if (q != 0xFFu) all_missing = false;
                r.qual[static_cast<size_t>(i)] = q;
            }
            if (all_missing) {
                std::fill(r.qual.begin(), r.qual.end(), static_cast<uint8_t>(cfg.default_bq));
            } else {
                for (int32_t i = 0; i < l_seq; ++i) {
                    if (r.qual[static_cast<size_t>(i)] == 0xFFu) {
                        r.qual[static_cast<size_t>(i)] = static_cast<uint8_t>(cfg.default_bq);
                    }
                }
            }

            out_reads.push_back(std::move(r));
        }
    }
}

} // namespace haploloom
