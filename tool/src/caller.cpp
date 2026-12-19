#include "caller.hpp"
#include "active_region.hpp"
#include "assembler.hpp"
#include "bam.hpp"
#include "bgzf.hpp"
#include "fasta.hpp"
#include "genotyper.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <vector>

namespace haploloom {
namespace {

struct ChunkSpec {
    int32_t start = 0;
    int32_t end = 0;
};

static void write_vcf(
    const std::string& out_path,
    const ContigRef& ref,
    const BamHeader& hdr,
    const std::vector<VcfRecord>& records) {
    std::ofstream out(out_path, std::ios::out | std::ios::trunc | std::ios::binary);
    if (!out) {
        throw std::runtime_error("Failed to open output VCF for writing: " + out_path);
    }

    out << "##fileformat=VCFv4.2\n";
    out << "##source=HaploLoom-0.1.0\n";
    out << "##contig=<ID=" << ref.name << ",length=" << ref.length << ">\n";
    out << "##platform=" << platform_name(hdr.platform) << "\n";
    out << "##FILTER=<ID=PASS,Description=\"All filters passed\">\n";
    out << "##FILTER=<ID=LowQual,Description=\"Variant QUAL below platform threshold\">\n";
    out << "##FILTER=<ID=LowDP,Description=\"Read depth below threshold\">\n";
    out << "##FILTER=<ID=LowMQ,Description=\"Mean mapping quality of alt-supporting reads below threshold\">\n";
    out << "##FILTER=<ID=LowAlt,Description=\"Insufficient alt-supporting fragment count\">\n";
    out << "##FILTER=<ID=LowAB,Description=\"Heterozygous allele balance below threshold\">\n";
    out << "##FILTER=<ID=StrandBias,Description=\"Excessive strand bias (SOR/FS)\">\n";
    out << "##FILTER=<ID=ReadEdge,Description=\"Alt observations clustered near read ends\">\n";
    out << "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total covering fragment depth\">\n";
    out << "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS mapping quality\">\n";
    out << "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled Fisher exact strand bias p-value\">\n";
    out << "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Strand Odds Ratio\">\n";
    out << "##INFO=<ID=EF,Number=1,Type=Float,Description=\"Fraction of alt reads near fragment edge\">\n";
    out << "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    out << "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n";
    out << "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Fragment depth\">\n";
    out << "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic fragment depths\">\n";
    out << "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Local phase set\">\n";
    out << "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" << hdr.sample_name << "\n";

    out << std::fixed;
    for (const VcfRecord& r : records) {
        out << ref.name << '\t'
            << (r.pos + 1) << "\t.\t"
            << r.ref << '\t';
        if (r.alts.empty()) {
            out << '.';
        } else {
            for (size_t i = 0; i < r.alts.size(); ++i) {
                if (i > 0) out << ',';
                out << r.alts[i];
            }
        }
        out << '\t' << std::setprecision(1) << r.qual
            << '\t' << r.filter
            << "\tDP=" << r.dp
            << ";MQ=" << std::setprecision(1) << r.mq
            << ";FS=" << std::setprecision(1) << r.fs
            << ";SOR=" << std::setprecision(2) << r.sor
            << ";EF=" << std::setprecision(2) << r.rprs
            << '\t';
        if (r.phased && r.ps > 0) {
            out << "GT:GQ:DP:AD:PS\t" << r.gt0 << '|' << r.gt1;
        } else {
            out << "GT:GQ:DP:AD\t" << r.gt0 << '/' << r.gt1;
        }
        out << ':' << r.gq << ':' << r.dp << ':';
        for (size_t i = 0; i < r.ad.size(); ++i) {
            if (i > 0) out << ',';
            out << r.ad[i];
        }
        if (r.phased && r.ps > 0) {
            out << ':' << r.ps;
        }
        out << '\n';
    }
    if (!out) {
        throw std::runtime_error("Failed while writing output VCF: " + out_path);
    }
}

static std::vector<VcfRecord> process_chunk(
    const BgzfFile& bam_file,
    const BamIndex& bam_idx,
    int32_t target_tid,
    const ContigRef& ref,
    const ChunkSpec& chunk,
    const CallerConfig& cfg) {
    const int32_t ref_len = static_cast<int32_t>(ref.length);
    const int32_t fetch_start = std::max<int32_t>(0, chunk.start - cfg.chunk_pad);
    const int32_t fetch_end = std::min<int32_t>(ref_len, chunk.end + cfg.chunk_pad);

    std::vector<ReadRecord> reads;
    fetch_bam_region(bam_file, bam_idx, target_tid, fetch_start, fetch_end, ref.seq, cfg, reads);
    if (reads.empty()) return {};

    auto regions = detect_active_regions(ref.seq, chunk.start, chunk.end, reads, cfg);
    if (regions.empty()) return {};

    std::vector<VcfRecord> chunk_recs;
    std::vector<ReadRecord> reg_reads;
    for (const ActiveRegion& reg : regions) {
        // Assign unique ownership to the chunk containing the core midpoint.
        int32_t mid = reg.core_start + (reg.core_end - reg.core_start) / 2;
        if (mid < chunk.start || mid >= chunk.end) continue;

        // Gather reads overlapping this active region's assembly window.
        reg_reads.clear();
        for (const ReadRecord& r : reads) {
            if (r.ref_end > reg.start && r.ref_start < reg.end) {
                reg_reads.push_back(r);
            }
        }
        if (reg_reads.empty()) continue;

        auto haps = assemble_haplotypes(ref.seq, reg.start, reg.end, reg_reads, cfg);
        if (haps.size() < 2) continue;

        auto frags = extract_region_fragments(reg_reads, reg.start, reg.end, ref.seq, cfg);
        if (frags.empty()) continue;

        auto recs = genotype_active_region(ref.seq, reg.core_start, reg.core_end, reg.start, reg.end, haps, frags, cfg);
        for (auto& rec : recs) {
            chunk_recs.push_back(std::move(rec));
        }
    }
    return chunk_recs;
}

} // namespace

void run_caller(
    const std::string& bam_path,
    const std::string& ref_path,
    const std::string& out_vcf_path,
    int threads) {
    if (threads < 1) threads = 1;

    ContigRef ref = load_reference_contig(ref_path);
    BgzfFile bam_file(bam_path);
    BamHeader hdr = read_bam_header(bam_file);

    auto tid_it = hdr.ref_to_tid.find(ref.name);
    if (tid_it == hdr.ref_to_tid.end()) {
        throw std::runtime_error("Reference contig '" + ref.name + "' not found in BAM header");
    }
    int32_t target_tid = tid_it->second;
    if (hdr.ref_lengths[static_cast<size_t>(target_tid)] != ref.length) {
        throw std::runtime_error("Contig length mismatch between FASTA and BAM header for '" + ref.name + "'");
    }

    CallerConfig cfg = CallerConfig::for_platform(hdr.platform);
    BamIndex bam_idx(bam_path, target_tid);

    // Deterministic macro-chunk partitioning independent of thread count.
    std::vector<ChunkSpec> chunks;
    const int32_t ref_len = static_cast<int32_t>(ref.length);
    for (int32_t pos = 0; pos < ref_len; pos += cfg.macro_chunk_size) {
        int32_t end = std::min(ref_len, pos + cfg.macro_chunk_size);
        chunks.push_back(ChunkSpec{pos, end});
    }

    std::vector<std::vector<VcfRecord>> chunk_results(chunks.size());
    std::atomic<size_t> next_idx{0};
    std::atomic<bool> failed{false};
    std::string err_msg;

    int n_workers = std::min(threads, static_cast<int>(chunks.size()));
    if (n_workers <= 1) {
        for (size_t i = 0; i < chunks.size(); ++i) {
            chunk_results[i] = process_chunk(bam_file, bam_idx, target_tid, ref, chunks[i], cfg);
        }
    } else {
        std::vector<std::thread> workers;
        workers.reserve(static_cast<size_t>(n_workers));
        for (int w = 0; w < n_workers; ++w) {
            workers.emplace_back([&]() {
                try {
                    for (;;) {
                        if (failed.load(std::memory_order_relaxed)) break;
                        size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                        if (idx >= chunks.size()) break;
                        chunk_results[idx] = process_chunk(bam_file, bam_idx, target_tid, ref, chunks[idx], cfg);
                    }
                } catch (const std::exception& ex) {
                    bool expected = false;
                    if (failed.compare_exchange_strong(expected, true)) {
                        err_msg = ex.what();
                    }
                }
            });
        }
        for (auto& t : workers) t.join();
        if (failed.load()) {
            throw std::runtime_error(err_msg.empty() ? "Worker thread failed" : err_msg);
        }
    }

    // Merge and deterministically sort records by (pos, ref, alts).
    std::vector<VcfRecord> all_records;
    for (auto& cr : chunk_results) {
        for (auto& r : cr) all_records.push_back(std::move(r));
    }
    std::sort(all_records.begin(), all_records.end(), [](const VcfRecord& a, const VcfRecord& b) {
        if (a.pos != b.pos) return a.pos < b.pos;
        if (a.ref != b.ref) return a.ref < b.ref;
        return a.alts < b.alts;
    });

    // Deduplicate identical (pos, ref, alts) records (keeping higher QUAL).
    std::vector<VcfRecord> dedup;
    dedup.reserve(all_records.size());
    for (auto& r : all_records) {
        if (!dedup.empty() && dedup.back().pos == r.pos &&
            dedup.back().ref == r.ref && dedup.back().alts == r.alts) {
            if (r.qual > dedup.back().qual) dedup.back() = std::move(r);
        } else {
            dedup.push_back(std::move(r));
        }
    }

    write_vcf(out_vcf_path, ref, hdr, dedup);
}

} // namespace haploloom
