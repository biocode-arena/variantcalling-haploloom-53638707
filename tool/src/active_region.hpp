#pragma once

#include "types.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace haploloom {

struct ActiveRegion {
    int32_t core_start = 0; // 0-based inclusive calling ownership core
    int32_t core_end = 0;   // 0-based exclusive calling ownership core
    int32_t start = 0;      // 0-based inclusive assembly/PairHMM window
    int32_t end = 0;        // 0-based exclusive assembly/PairHMM window
    double max_score = 0.0;
};

// Computes per-position homopolymer run lengths (1-based count of identical base run).
std::vector<int> compute_hp_lengths(const std::string& seq);

// Finds candidate active regions whose core lies inside [chunk_start, chunk_end)
// (scanning reads over [scan_start, scan_end) to catch boundary events cleanly).
std::vector<ActiveRegion> detect_active_regions(
    const std::string& ref_seq,
    int32_t chunk_start,
    int32_t chunk_end,
    const std::vector<ReadRecord>& reads,
    const CallerConfig& cfg);

} // namespace haploloom
