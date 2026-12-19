#pragma once

#include "types.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace haploloom {

struct Haplotype {
    std::string seq;
    bool is_ref = false;
    int dbg_support = 0;
    std::vector<VariantAllele> events; // canonical left-aligned alleles relative to contig ref
};

// Slices reads overlapping [reg_start, reg_end) into region-local Fragment objects.
// For Illumina with merge_overlapping_mates=true, overlapping paired-end mates sharing qname
// are merged into a single fragment to eliminate PCR-error double-counting.
std::vector<Fragment> extract_region_fragments(
    const std::vector<ReadRecord>& reads,
    int32_t reg_start,
    int32_t reg_end,
    const std::string& ref_seq,
    const CallerConfig& cfg);

// Normalizes a variant allele (left-aligns and trims parsimoniously per Tan et al. 2015).
VariantAllele normalize_allele(int32_t pos, std::string ref, std::string alt, const std::string& full_ref);

// Aligns haplotype `hap_seq` globally to `ref_seq[reg_start..reg_end)` using Gotoh affine-gap DP
// and decomposes differences into canonical left-aligned atomic VariantAllele records.
std::vector<VariantAllele> decompose_haplotype(
    const std::string& hap_seq,
    int32_t reg_start,
    int32_t reg_end,
    const std::string& full_ref);

// Builds deduplicated candidate haplotypes for [reg_start, reg_end).
// Haplotype 0 is always the reference sequence.
std::vector<Haplotype> assemble_haplotypes(
    const std::string& full_ref,
    int32_t reg_start,
    int32_t reg_end,
    const std::vector<ReadRecord>& region_reads,
    const CallerConfig& cfg);

} // namespace haploloom
