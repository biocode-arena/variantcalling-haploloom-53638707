#include "fasta.hpp"

#include <cctype>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace haploloom {

ContigRef load_reference_contig(const std::string& fasta_path) {
    const std::string fai_path = fasta_path + ".fai";
    std::ifstream fai(fai_path);
    if (!fai) {
        throw std::runtime_error("Missing reference index: " + fai_path);
    }

    std::string line;
    if (!std::getline(fai, line)) {
        throw std::runtime_error("Empty reference index: " + fai_path);
    }
    std::istringstream iss(line);
    std::string name;
    int64_t length = 0, offset = 0, linebases = 0, linewidth = 0;
    if (!(iss >> name >> length >> offset >> linebases >> linewidth) ||
        name.empty() || length <= 0 || offset < 0 || linebases <= 0 || linewidth < linebases) {
        throw std::runtime_error("Malformed .fai entry: " + line);
    }

    FILE* fp = std::fopen(fasta_path.c_str(), "rb");
    if (!fp) {
        throw std::runtime_error("Failed to open reference FASTA: " + fasta_path);
    }
    // Verify FASTA header name matches first contig.
    char hdr_buf[512];
    if (!std::fgets(hdr_buf, sizeof(hdr_buf), fp)) {
        std::fclose(fp);
        throw std::runtime_error("Empty reference FASTA: " + fasta_path);
    }
    if (hdr_buf[0] != '>') {
        std::fclose(fp);
        throw std::runtime_error("Invalid reference FASTA header in: " + fasta_path);
    }
    std::string hdr_name;
    for (size_t i = 1; hdr_buf[i] != '\0'; ++i) {
        if (std::isspace(static_cast<unsigned char>(hdr_buf[i]))) break;
        hdr_name.push_back(hdr_buf[i]);
    }
    if (hdr_name != name) {
        std::fclose(fp);
        throw std::runtime_error("FASTA first contig '" + hdr_name + "' does not match .fai '" + name + "'");
    }

    if (fseeko(fp, static_cast<off_t>(offset), SEEK_SET) != 0) {
        std::fclose(fp);
        throw std::runtime_error("Failed to seek reference FASTA");
    }

    ContigRef ref;
    ref.name = name;
    ref.length = length;
    ref.seq.reserve(static_cast<size_t>(length));

    int64_t full_lines = length / linebases;
    int64_t rem = length % linebases;
    int64_t bytes_to_read = full_lines * linewidth + rem;
    std::vector<char> chunk(1 << 20);

    int64_t left = bytes_to_read;
    while (left > 0) {
        size_t want = static_cast<size_t>(left < static_cast<int64_t>(chunk.size()) ? left : static_cast<int64_t>(chunk.size()));
        size_t got = std::fread(chunk.data(), 1, want, fp);
        if (got == 0) {
            std::fclose(fp);
            throw std::runtime_error("Truncated reference FASTA sequence");
        }
        for (size_t i = 0; i < got; ++i) {
            char c = chunk[i];
            if (c == '\n' || c == '\r') continue;
            switch (c) {
                case 'a': case 'A': ref.seq.push_back('A'); break;
                case 'c': case 'C': ref.seq.push_back('C'); break;
                case 'g': case 'G': ref.seq.push_back('G'); break;
                case 't': case 'T': ref.seq.push_back('T'); break;
                case 'n': case 'N': ref.seq.push_back('N'); break;
                default:
                    std::fclose(fp);
                    throw std::runtime_error(std::string("Invalid reference FASTA base: ") + c);
            }
        }
        left -= static_cast<int64_t>(got);
    }
    std::fclose(fp);

    if (static_cast<int64_t>(ref.seq.size()) != length) {
        throw std::runtime_error("Reference sequence length mismatch against .fai");
    }
    return ref;
}

} // namespace haploloom
