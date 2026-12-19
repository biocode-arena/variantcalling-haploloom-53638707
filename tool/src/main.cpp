#include "caller.hpp"

#include <cstdlib>
#include <exception>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    if (argc != 5) {
        std::cerr << "Usage: " << (argc > 0 ? argv[0] : "haploloom")
                  << " <reads.bam> <ref.fa> <out.vcf> <threads>\n";
        return 2;
    }
    try {
        std::string bam_path = argv[1];
        std::string ref_path = argv[2];
        std::string out_path = argv[3];
        char* endp = nullptr;
        long threads = std::strtol(argv[4], &endp, 10);
        if (!endp || *endp != '\0' || threads < 1 || threads > 256) {
            std::cerr << "Error: invalid thread count '" << argv[4] << "'\n";
            return 2;
        }
        haploloom::run_caller(bam_path, ref_path, out_path, static_cast<int>(threads));
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }
    return 0;
}
