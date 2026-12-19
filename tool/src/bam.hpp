#pragma once

#include "bgzf.hpp"
#include "types.hpp"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace haploloom {

struct BaiChunk {
    uint64_t beg = 0;
    uint64_t end = 0;
};

struct BaiRefIndex {
    std::unordered_map<uint32_t, std::vector<BaiChunk>> bins;
    std::vector<uint64_t> linear;
};

struct BamHeader {
    std::string text;
    std::vector<std::string> ref_names;
    std::vector<int32_t> ref_lengths;
    std::unordered_map<std::string, int32_t> ref_to_tid;
    Platform platform = Platform::ILLUMINA;
    std::string sample_name = "SAMPLE";
};

class BamIndex {
public:
    explicit BamIndex(const std::string& bam_path, int32_t target_tid);

    // Returns merged virtual-offset chunks overlapping [beg_0, end_0).
    std::vector<BaiChunk> query(int32_t beg_0, int32_t end_0) const;
    bool has_data() const { return !ref_idx_.bins.empty() || !ref_idx_.linear.empty(); }

private:
    int32_t target_tid_ = -1;
    BaiRefIndex ref_idx_;
};

// Reads and validates BAM header (including strict @RG PL checks).
BamHeader read_bam_header(const BgzfFile& file);

// Reads all alignments overlapping [beg_0, end_0) on target_tid using the BAI index.
// Skips unmapped (0x4), secondary (0x100), QC-fail (0x200), duplicate (0x400),
// and (unless include_supplementary) supplementary (0x800).
void fetch_bam_region(
    const BgzfFile& file,
    const BamIndex& index,
    int32_t target_tid,
    int32_t beg_0,
    int32_t end_0,
    const std::string& ref_seq,
    const CallerConfig& cfg,
    std::vector<ReadRecord>& out_reads);

} // namespace haploloom
