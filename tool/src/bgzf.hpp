#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace haploloom {

// Thread-safe random-access BGZF reader using POSIX pread and a pure C++20
// RFC 1951 DEFLATE inflater (no external zlib dependency).
class BgzfFile {
public:
    explicit BgzfFile(const std::string& path);
    ~BgzfFile();

    BgzfFile(const BgzfFile&) = delete;
    BgzfFile& operator=(const BgzfFile&) = delete;

    uint64_t file_size() const { return file_size_; }
    int fd() const { return fd_; }

private:
    int fd_ = -1;
    uint64_t file_size_ = 0;
};

// Per-thread streaming cursor over a BgzfFile.
class BgzfReader {
public:
    explicit BgzfReader(const BgzfFile& file);

    void seek(uint64_t virtual_offset);
    uint64_t tell() const { return (cur_coffset_ << 16) | static_cast<uint64_t>(cur_uoffset_); }

    // Reads exactly n bytes into dst. Returns false on clean EOF before any bytes read.
    // Throws std::runtime_error on truncated/corrupt stream.
    bool read_exact(void* dst, size_t n);

private:
    bool load_next_block(uint64_t coffset);

    const BgzfFile& file_;
    uint64_t cur_coffset_ = 0;
    uint64_t next_coffset_ = 0;
    size_t cur_uoffset_ = 0;
    std::vector<uint8_t> raw_buf_;
    std::vector<uint8_t> block_buf_;
    bool eof_ = false;
};

// Inflates a single RFC 1951 DEFLATE stream into dst.
void inflate_deflate(const uint8_t* src, size_t src_len, std::vector<uint8_t>& dst);

} // namespace haploloom
