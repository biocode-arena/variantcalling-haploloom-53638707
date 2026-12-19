#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace haploloom {

enum class Platform {
    ILLUMINA,
    HIFI,
    ONT,
};

inline const char* platform_name(Platform p) {
    switch (p) {
        case Platform::ILLUMINA: return "ILLUMINA";
        case Platform::HIFI: return "PACBIO";
        case Platform::ONT: return "ONT";
    }
    return "UNKNOWN";
}

inline int base_to_idx(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

struct CigarOp {
    char op;      // M, I, D, N, S, H, P, =, X
    uint32_t len;
};

struct ReadRecord {
    int32_t ref_start = 0;   // 0-based inclusive
    int32_t ref_end = 0;     // 0-based exclusive
    int32_t mate_pos = -1;
    int32_t mate_tid = -1;
    int32_t tlen = 0;
    uint16_t flag = 0;
    uint8_t mapq = 0;
    bool is_rev = false;
    bool is_paired = false;
    bool is_read1 = false;
    std::string qname;
    std::string seq;             // uppercase ACGTN
    std::vector<uint8_t> qual;   // Phred quality values
    std::vector<CigarOp> cigar;
};

// Fragment-level observation used by PairHMM and genotyping.
// Paired overlapping Illumina mates can be merged into one fragment sequence.
struct Fragment {
    int32_t ref_start = 0;
    int32_t ref_end = 0;
    uint8_t mapq = 0;
    bool has_fwd = false;
    bool has_rev = false;
    bool is_merged_pair = false;
    uint8_t left_clip = 0;
    uint8_t right_clip = 0;
    uint64_t qname_hash = 0;
    std::string seq;
    std::vector<uint8_t> qual;
    std::vector<int32_t> read_pos_to_ref; // optional anchor map (-1 for ins/clip), same len as seq
};

struct VariantAllele {
    int32_t pos = 0;     // 0-based on contig
    std::string ref;
    std::string alt;

    bool operator==(const VariantAllele& o) const {
        return pos == o.pos && ref == o.ref && alt == o.alt;
    }
    bool operator<(const VariantAllele& o) const {
        if (pos != o.pos) return pos < o.pos;
        if (ref != o.ref) return ref < o.ref;
        return alt < o.alt;
    }
    bool is_snp() const { return ref.size() == 1 && alt.size() == 1 && ref[0] != alt[0]; }
    bool is_indel() const { return ref.size() != alt.size(); }
};

struct VcfRecord {
    int32_t pos = 0; // 0-based on contig (written as pos + 1)
    std::string ref;
    std::vector<std::string> alts;
    double qual = 0.0;
    int gq = 0;
    int dp = 0;
    std::vector<int> ad;
    std::vector<int> ad_fwd;
    std::vector<int> ad_rev;
    double sor = 0.0;
    double fs = 0.0;
    double mq = 0.0;
    double rprs = 0.0; // read-position edge fraction or z-like metric
    int gt0 = 0;
    int gt1 = 0;
    bool phased = false;
    int32_t ps = -1; // 1-based phase set if phased
    std::string filter = "PASS";
};

struct CallerConfig {
    Platform platform = Platform::ILLUMINA;

    // Platform defaults
    int macro_chunk_size = 100000;
    int chunk_pad = 1000;
    int min_mapq = 1;
    int default_bq = 20;
    bool include_supplementary = false;
    bool dedup_overlapping_mates = true;
    int max_lowbq_mismatches = 6; // skip Illumina dark-cycle poly-base burst reads

    // Active region detection
    double active_p_err = 0.01;
    double active_min_qual = 12.0;      // Phred-scaled activity threshold
    double active_min_indel_frac = 0.08;
    int active_min_indel_count = 2;
    int active_min_clip_len = 5;
    int active_min_clip_count = 2;
    double active_min_clip_frac = 0.12;
    int active_merge_dist = 55;
    int active_pad = 35;                // core pad used for merging nearby variants
    int asm_flank = 55;                 // extra assembly/PairHMM flank added after merging
    int active_max_len = 340;
    int max_reads_per_region = 120;

    // Local assembly
    std::vector<int> kmer_sizes = {19, 31, 45, 55};
    int min_kmer_bq = 10;
    int min_dbg_prune = 2;
    double min_dbg_prune_frac = 0.04;
    int max_dbg_haplotypes = 64;
    int max_eval_haplotypes = 36;
    int max_cigar_single_haps = 20;
    int min_cigar_alt_count = 2;
    double min_cigar_alt_frac = 0.06;
    int min_spanning_count = 2;

    // PairHMM parameters
    int max_bq = 37;
    int min_bq = 6;
    double bq_global_cap = 37.0;
    double pcr_indel_base_q = 42.0;     // base gap-open Phred outside homopolymer/STR
    double pcr_indel_hp_base_q = 30.0;  // total tract slippage Phred at repeat length 4
    double pcr_indel_hp_slope = 0.7;    // total tract Phred reduction per repeat base beyond 4
    double pcr_indel_hp_min_q = 17.0;   // floor total tract slippage Phred in long repeats
    double gap_extend_q = 10.0;         // Phred gap-extend probability (0.1)
    double p_indel_ins_mult = 1.0;
    double p_indel_del_mult = 1.0;
    double read_outlier_prob = 1e-4;    // protects against single mismapped MQ60 read
    double mapq_cap_offset = 0.0;
    int pairhmm_min_band = 20;

    // Genotyping priors (log10)
    double prior_het_snp = -3.0;
    double prior_hom_snp = -3.3;
    double prior_het_indel = -3.9;
    double prior_hom_indel = -4.2;
    double prior_indel_len_pen = -0.05; // per bp beyond 1bp
    double prior_multiallelic_adj = 0.6; // bonus when two non-ref alleles share a site

    // Filtering thresholds
    double min_snp_qual = 20.0;
    double min_indel_qual = 20.0;
    double min_mq = 12.0;
    double min_het_ab_snp = 0.14;
    double min_het_ab_indel = 0.14;
    int min_dp = 3;
    double max_sor_snp = 3.0;
    double max_sor_indel = 4.0;
    double max_fs_snp = 60.0;
    double max_fs_indel = 80.0;
    double min_alt_reads_snp = 2.0;
    double min_alt_reads_indel = 2.0;
    double max_edge_frac = 0.90;
    int edge_margin = 4;

    static CallerConfig for_platform(Platform p) {
        CallerConfig c;
        c.platform = p;
        if (p == Platform::ILLUMINA) {
            return c;
        } else if (p == Platform::HIFI) {
            c.macro_chunk_size = 100000;
            c.chunk_pad = 500;
            c.default_bq = 25;
            c.dedup_overlapping_mates = false;
            c.max_lowbq_mismatches = 0;
            c.active_p_err = 0.008;
            c.active_min_qual = 14.0;
            c.active_min_indel_frac = 0.12;
            c.active_min_indel_count = 2;
            c.active_min_clip_len = 15;
            c.active_min_clip_count = 3;
            c.active_min_clip_frac = 0.20;
            c.active_merge_dist = 70;
            c.active_pad = 45;
            c.asm_flank = 70;
            c.active_max_len = 420;
            c.max_reads_per_region = 80;
            c.kmer_sizes = {21, 35, 51};
            c.min_kmer_bq = 12;
            c.min_dbg_prune = 2;
            c.min_dbg_prune_frac = 0.08;
            c.min_cigar_alt_count = 2;
            c.min_cigar_alt_frac = 0.10;
            c.max_bq = 35;
            c.bq_global_cap = 35.0;
            c.pcr_indel_base_q = 32.0;
            c.pcr_indel_hp_base_q = 26.0;
            c.pcr_indel_hp_slope = 0.8;
            c.pcr_indel_hp_min_q = 14.0;
            c.gap_extend_q = 8.0;
            c.read_outlier_prob = 1e-4;
            c.pairhmm_min_band = 24;
            c.min_snp_qual = 12.0;
            c.min_indel_qual = 16.0;
            c.min_het_ab_snp = 0.18;
            c.min_het_ab_indel = 0.18;
            c.max_sor_snp = 4.5;
            c.max_sor_indel = 5.0;
        } else { // ONT
            c.macro_chunk_size = 100000;
            c.chunk_pad = 500;
            c.default_bq = 12;
            c.dedup_overlapping_mates = false;
            c.max_lowbq_mismatches = 0;
            c.active_p_err = 0.04;
            c.active_min_qual = 18.0;
            c.active_min_indel_frac = 0.20;
            c.active_min_indel_count = 3;
            c.active_min_clip_len = 25;
            c.active_min_clip_count = 4;
            c.active_min_clip_frac = 0.25;
            c.active_merge_dist = 70;
            c.active_pad = 45;
            c.asm_flank = 70;
            c.active_max_len = 420;
            c.max_reads_per_region = 80;
            c.kmer_sizes = {15, 25, 35};
            c.min_kmer_bq = 8;
            c.min_dbg_prune = 3;
            c.min_dbg_prune_frac = 0.15;
            c.min_cigar_alt_count = 3;
            c.min_cigar_alt_frac = 0.15;
            c.max_bq = 28;
            c.bq_global_cap = 28.0;
            c.pcr_indel_base_q = 22.0;
            c.pcr_indel_hp_base_q = 18.0;
            c.pcr_indel_hp_slope = 0.6;
            c.pcr_indel_hp_min_q = 9.0;
            c.gap_extend_q = 6.0;
            c.read_outlier_prob = 5e-4;
            c.pairhmm_min_band = 32;
            c.min_snp_qual = 15.0;
            c.min_indel_qual = 20.0;
            c.min_het_ab_snp = 0.20;
            c.min_het_ab_indel = 0.22;
            c.max_sor_snp = 4.0;
            c.max_sor_indel = 4.0;
        }
        return c;
    }
};

} // namespace haploloom
