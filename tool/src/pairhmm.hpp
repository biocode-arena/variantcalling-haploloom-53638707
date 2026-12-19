#pragma once

#include "types.hpp"

#include <string>
#include <vector>

namespace haploloom {

struct HapModel {
    std::string seq;
    std::vector<double> m2i;     // gap-open prob to I at each hap pos
    std::vector<double> m2d;     // gap-open prob to D at each hap pos
    std::vector<double> m2m;     // 1 - m2i - m2d
    std::vector<double> prefix_log_m2m; // prefix sum of log(m2m) for O(1) exact-match fast path
};

// Reusable per-thread scratch workspace to eliminate repeated heap allocations in PairHMM.
struct PairHmmWorkspace {
    std::vector<double> prevM, prevI, prevD;
    std::vector<double> curM, curI, curD;
    std::vector<double> match_prob, mism_prob;
};

// Precomputes homopolymer-aware PairHMM transition parameters for a haplotype.
HapModel build_hap_model(const std::string& hap_seq, const CallerConfig& cfg);

// Computes natural-log forward probability ln P(frag | hap) using a banded
// linear-space Gotoh PairHMM with dynamic rescaling and unbanded fallback.
double pairhmm_log_likelihood(
    const Fragment& frag,
    const HapModel& hap,
    int32_t reg_start,
    int32_t ref_hap_len,
    const CallerConfig& cfg,
    PairHmmWorkspace* ws = nullptr);

} // namespace haploloom
