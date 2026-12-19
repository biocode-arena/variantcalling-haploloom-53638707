#pragma once

#include "assembler.hpp"
#include "types.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace haploloom {

// Runs PairHMM evaluation, per-site haplotype-marginalized diploid Bayesian genotyping,
// canonical multi-allelic VCF projection, and site-level filtering for one active region.
std::vector<VcfRecord> genotype_active_region(
    const std::string& full_ref,
    int32_t core_start,
    int32_t core_end,
    int32_t reg_start,
    int32_t reg_end,
    const std::vector<Haplotype>& assembled_haps,
    const std::vector<Fragment>& fragments,
    const CallerConfig& cfg);

} // namespace haploloom
