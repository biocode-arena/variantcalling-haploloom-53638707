#pragma once

#include <cstdint>
#include <string>

namespace haploloom {

struct ContigRef {
    std::string name;
    int64_t length = 0;
    std::string seq; // uppercase ACGTN
};

// Reads the first contig from ref.fa using the adjacent ref.fa.fai index.
ContigRef load_reference_contig(const std::string& fasta_path);

} // namespace haploloom
