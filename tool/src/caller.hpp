#pragma once

#include "types.hpp"

#include <string>

namespace haploloom {

// Executes the full HaploLoom variant calling pipeline and writes plain VCF 4.2 to out_vcf_path.
void run_caller(
    const std::string& bam_path,
    const std::string& ref_path,
    const std::string& out_vcf_path,
    int threads);

} // namespace haploloom
