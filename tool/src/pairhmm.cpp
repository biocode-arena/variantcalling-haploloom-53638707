#include "pairhmm.hpp"
#include "active_region.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

namespace haploloom {
namespace {

static const std::array<double, 64>& phred_to_prob_table() {
    static const std::array<double, 64> tbl = []() {
        std::array<double, 64> a{};
        for (int q = 0; q < 64; ++q) {
            a[static_cast<size_t>(q)] = std::pow(10.0, -static_cast<double>(q) / 10.0);
        }
        return a;
    }();
    return tbl;
}

static double phred_to_prob(double q) {
    return std::pow(10.0, -q / 10.0);
}

// Compute effective local repeat length (max of homopolymer run and period-2 STR run) for each position.
static std::vector<int> compute_str_context(const std::string& seq) {
    const int n = static_cast<int>(seq.size());
    std::vector<int> ctx = compute_hp_lengths(seq);
    // Also detect dinucleotide repeats (period 2), e.g., ATATATAT -> copy count.
    int i = 0;
    while (i + 5 < n) {
        if (seq[i] != 'N' && seq[i + 1] != 'N' && seq[i] != seq[i + 1]) {
            int j = i + 2;
            while (j + 1 < n && seq[j] == seq[i] && seq[j + 1] == seq[i + 1]) j += 2;
            int copies = (j - i) / 2;
            if (copies >= 3) {
                // Treat repeat units like effective homopolymer length for slippage risk.
                int eff = copies + 2;
                for (int k = i; k < j; ++k) {
                    if (eff > ctx[k]) ctx[k] = eff;
                }
            }
            i = (copies >= 3) ? j : (i + 1);
        } else {
            ++i;
        }
    }
    return ctx;
}

// Quick 11-mer anchor seed to estimate the read-to-haplotype shift j - i.
static int estimate_shift(const Fragment& frag, const std::string& hap, int32_t reg_start, bool& found_seed) {
    found_seed = false;
    const int m = static_cast<int>(frag.seq.size());
    const int n = static_cast<int>(hap.size());
    const int fallback = (frag.ref_start - reg_start) - static_cast<int>(frag.left_clip);
    const int k = 11;
    if (m < k + 4 || n < k) return fallback;

    // Try 3 positions: middle, quarter, three-quarter.
    const int probes[3] = {m / 2 - k / 2, m / 4, (3 * m) / 4 - k};
    for (int qi : probes) {
        if (qi < 0 || qi + k > m) continue;
        // Skip probes with N.
        bool ok = true;
        for (int t = 0; t < k; ++t) {
            if (frag.seq[qi + t] == 'N') { ok = false; break; }
        }
        if (!ok) continue;
        // Search near fallback first for uniqueness and speed.
        int exp_j = qi + fallback;
        int lo = std::max(0, exp_j - 60);
        int hi = std::min(n - k, exp_j + 60);
        int hit = -1;
        int hits = 0;
        for (int j = lo; j <= hi; ++j) {
            if (hap.compare(static_cast<size_t>(j), static_cast<size_t>(k), frag.seq, static_cast<size_t>(qi), static_cast<size_t>(k)) == 0) {
                hit = j;
                ++hits;
                if (hits > 1) break;
            }
        }
        if (hits == 1) {
            found_seed = true;
            return hit - qi;
        }
    }
    return fallback;
}

static double forward_dp(
    const Fragment& frag,
    const HapModel& hap,
    int shift,
    int band_w,
    bool unbanded,
    double init_m,
    double gap_ext,
    double gap_ext_stay,
    const double* match_prob,
    const double* mism_prob,
    PairHmmWorkspace& ws) {
    const int m = static_cast<int>(frag.seq.size());
    const int n = static_cast<int>(hap.seq.size());
    const std::string& rs = frag.seq;
    const std::string& hs = hap.seq;
    const double* m2i = hap.m2i.data();
    const double* m2d = hap.m2d.data();
    const double* m2m = hap.m2m.data();

    // Rolling 1D buffers of size n + 2 reused via workspace (zero heap churn!).
    const size_t N2 = static_cast<size_t>(n + 2);
    if (ws.prevM.size() < N2) {
        ws.prevM.assign(N2, 0.0);
        ws.prevI.assign(N2, 0.0);
        ws.prevD.assign(N2, 0.0);
        ws.curM.assign(N2, 0.0);
        ws.curI.assign(N2, 0.0);
        ws.curD.assign(N2, 0.0);
    }
    double* prevM = ws.prevM.data();
    double* prevI = ws.prevI.data();
    double* prevD = ws.prevD.data();
    double* curM = ws.curM.data();
    double* curI = ws.curI.data();
    double* curD = ws.curD.data();

    double log_scale = 0.0;
    int prev_lo = 1, prev_hi = 0;

    for (int i = 1; i <= m; ++i) {
        int j_lo = 1;
        int j_hi = n;
        if (!unbanded) {
            j_lo = std::max(1, i + shift - band_w);
            j_hi = std::min(n, i + shift + band_w);
            if (j_lo > j_hi) return -std::numeric_limits<double>::infinity();
        }
        const char rb = rs[i - 1];
        const double mp = match_prob[i - 1];
        const double mm = mism_prob[i - 1];
        const bool rb_is_n = (rb == 'N');
        double rmax = 0.0;

        if (i == 1) {
            if (rb_is_n) {
                for (int j = j_lo; j <= j_hi; ++j) {
                    double v = init_m * 0.25;
                    curM[j] = v; curI[j] = 0.0; curD[j] = 0.0;
                    if (v > rmax) rmax = v;
                }
            } else {
                for (int j = j_lo; j <= j_hi; ++j) {
                    char hb = hs[j - 1];
                    double em = (hb == rb) ? mp : ((hb == 'N') ? 0.25 : mm);
                    double v = init_m * em;
                    curM[j] = v; curI[j] = 0.0; curD[j] = 0.0;
                    if (v > rmax) rmax = v;
                }
            }
            for (int j = j_lo + 1; j <= j_hi; ++j) {
                double vd = m2d[j - 1] * curM[j - 1] + gap_ext * curD[j - 1];
                curD[j] = vd;
                if (vd > rmax) rmax = vd;
            }
            if (rmax == 0.0) return -std::numeric_limits<double>::infinity();
            if (rmax < 1e-100 || rmax > 1e100) {
                double inv = 1.0 / rmax;
                for (int j = j_lo; j <= j_hi; ++j) {
                    curM[j] *= inv;
                    curD[j] *= inv;
                }
                log_scale += std::log(rmax);
            }
        } else {
            // Zero only border cells outside [prev_lo, prev_hi] that the inner loop will read.
            int clear_lo = std::max(0, j_lo - 1);
            int clear_hi = std::min(n + 1, j_hi + 1);
            for (int j = clear_lo; j < prev_lo && j <= clear_hi; ++j) {
                prevM[j] = 0.0; prevI[j] = 0.0; prevD[j] = 0.0;
            }
            for (int j = std::max(clear_lo, prev_hi + 1); j <= clear_hi; ++j) {
                prevM[j] = 0.0; prevI[j] = 0.0; prevD[j] = 0.0;
            }
            curM[j_lo - 1] = 0.0;
            curI[j_lo - 1] = 0.0;
            curD[j_lo - 1] = 0.0;

            if (!rb_is_n) {
                for (int j = j_lo; j <= j_hi; ++j) {
                    const char hb = hs[j - 1];
                    const double em = (hb == rb) ? mp : ((hb == 'N') ? 0.25 : mm);
                    const double vm = em * (m2m[j - 1] * prevM[j - 1] + gap_ext_stay * (prevI[j - 1] + prevD[j - 1]));
                    const double vi = m2i[j - 1] * prevM[j] + gap_ext * prevI[j];
                    const double vd = m2d[j - 1] * curM[j - 1] + gap_ext * curD[j - 1];
                    curM[j] = vm;
                    curI[j] = vi;
                    curD[j] = vd;
                    double cmax = vm > vi ? vm : vi;
                    if (vd > cmax) cmax = vd;
                    if (cmax > rmax) rmax = cmax;
                }
            } else {
                for (int j = j_lo; j <= j_hi; ++j) {
                    const double vm = 0.25 * (m2m[j - 1] * prevM[j - 1] + gap_ext_stay * (prevI[j - 1] + prevD[j - 1]));
                    const double vi = m2i[j - 1] * prevM[j] + gap_ext * prevI[j];
                    const double vd = m2d[j - 1] * curM[j - 1] + gap_ext * curD[j - 1];
                    curM[j] = vm;
                    curI[j] = vi;
                    curD[j] = vd;
                    double cmax = vm > vi ? vm : vi;
                    if (vd > cmax) cmax = vd;
                    if (cmax > rmax) rmax = cmax;
                }
            }

            if (rmax == 0.0) return -std::numeric_limits<double>::infinity();
            if (rmax < 1e-100 || rmax > 1e100) {
                double inv = 1.0 / rmax;
                for (int j = j_lo; j <= j_hi; ++j) {
                    curM[j] *= inv;
                    curI[j] *= inv;
                    curD[j] *= inv;
                }
                log_scale += std::log(rmax);
            }
        }
        std::swap(prevM, curM);
        std::swap(prevI, curI);
        std::swap(prevD, curD);
        prev_lo = j_lo;
        prev_hi = j_hi;
    }

    double total = 0.0;
    for (int j = prev_lo; j <= prev_hi; ++j) {
        total += prevM[j] + prevI[j];
    }
    if (total <= 0.0) return -std::numeric_limits<double>::infinity();
    return log_scale + std::log(total);
}

} // namespace

HapModel build_hap_model(const std::string& hap_seq, const CallerConfig& cfg) {
    HapModel hm;
    hm.seq = hap_seq;
    const size_t n = hap_seq.size();
    hm.m2i.resize(n);
    hm.m2d.resize(n);
    hm.m2m.resize(n);
    hm.prefix_log_m2m.resize(n + 1, 0.0);

    std::vector<int> str_ctx = compute_str_context(hap_seq);
    for (size_t j = 0; j < n; ++j) {
        int rlen = str_ctx[j];
        double p_go = 0.0;
        if (rlen >= 4) {
            // Normalize by repeat tract length because the forward PairHMM sums over
            // all `rlen` equivalent gap placements across the repeat.
            double q_tract = cfg.pcr_indel_hp_base_q - cfg.pcr_indel_hp_slope * static_cast<double>(rlen - 4);
            if (q_tract < cfg.pcr_indel_hp_min_q) q_tract = cfg.pcr_indel_hp_min_q;
            p_go = phred_to_prob(q_tract) / static_cast<double>(rlen);
        } else {
            p_go = phred_to_prob(cfg.pcr_indel_base_q);
        }
        // Clamp safely so m2m stays well positive.
        double p_i = std::clamp(p_go * cfg.p_indel_ins_mult, 1e-6, 0.25);
        double p_d = std::clamp(p_go * cfg.p_indel_del_mult, 1e-6, 0.25);
        hm.m2i[j] = p_i;
        hm.m2d[j] = p_d;
        hm.m2m[j] = 1.0 - p_i - p_d;
        hm.prefix_log_m2m[j + 1] = hm.prefix_log_m2m[j] + std::log(hm.m2m[j]);
    }
    return hm;
}

double pairhmm_log_likelihood(
    const Fragment& frag,
    const HapModel& hap,
    int32_t reg_start,
    int32_t ref_hap_len,
    const CallerConfig& cfg,
    PairHmmWorkspace* ws_ptr) {
    const int m = static_cast<int>(frag.seq.size());
    const int n = static_cast<int>(hap.seq.size());
    if (m == 0 || n == 0) return 0.0;

    PairHmmWorkspace local_ws;
    PairHmmWorkspace& ws = ws_ptr ? *ws_ptr : local_ws;

    // Precompute per-read-base match/mismatch emission probabilities.
    const auto& ptbl = phred_to_prob_table();
    if (ws.match_prob.size() < static_cast<size_t>(m)) {
        ws.match_prob.resize(static_cast<size_t>(m));
        ws.mism_prob.resize(static_cast<size_t>(m));
    }
    double* match_prob = ws.match_prob.data();
    double* mism_prob = ws.mism_prob.data();
    const int max_q = std::clamp(cfg.max_bq, 10, 60);
    const int min_q = std::clamp(cfg.min_bq, 2, max_q);
    for (int i = 0; i < m; ++i) {
        int q = std::clamp(static_cast<int>(frag.qual[i]), min_q, max_q);
        double e = ptbl[static_cast<size_t>(q)];
        match_prob[static_cast<size_t>(i)] = 1.0 - e;
        mism_prob[static_cast<size_t>(i)] = e / 3.0;
    }

    // Fixed start prior across all haplotypes of the active region avoids insertion length bias.
    const double init_m = 1.0 / static_cast<double>(std::max<int32_t>(1, ref_hap_len));
    const double gap_ext = phred_to_prob(cfg.gap_extend_q);
    const double gap_ext_stay = 1.0 - gap_ext;

    bool found_seed = false;
    int shift = estimate_shift(frag, hap.seq, reg_start, found_seed);

    // Fast path for exact ungapped substring matches (no N in read): exact diagonal probability
    // agrees with full forward PairHMM to < 1e-3 nats when no base is ultra-low quality.
    if (shift >= 0 && shift + m <= n) {
        if (std::memcmp(hap.seq.data() + shift, frag.seq.data(), static_cast<size_t>(m)) == 0) {
            bool has_n = false;
            double log_em = 0.0;
            for (int i = 0; i < m; ++i) {
                if (frag.seq[i] == 'N') { has_n = true; break; }
                log_em += std::log(match_prob[i]);
            }
            if (!has_n) {
                double log_tr = (m > 1) ? (hap.prefix_log_m2m[shift + m - 1] - hap.prefix_log_m2m[shift]) : 0.0;
                return std::log(init_m) + log_em + log_tr;
            }
        }
    }

    int len_diff = std::abs(n - ref_hap_len);
    int band_w = found_seed ? std::max(10, len_diff + 10) : std::max(cfg.pairhmm_min_band, len_diff + 24);
    if (frag.left_clip > 0 || frag.right_clip > 0) {
        band_w = std::max(band_w, static_cast<int>(std::max(frag.left_clip, frag.right_clip)) + 16);
    }

    bool use_unbanded = (band_w * 2 >= n);
    double ll = forward_dp(frag, hap, shift, band_w, use_unbanded, init_m, gap_ext, gap_ext_stay,
                           match_prob, mism_prob, ws);
    if (!use_unbanded && !std::isfinite(ll)) {
        ll = forward_dp(frag, hap, shift, band_w, true, init_m, gap_ext, gap_ext_stay,
                        match_prob, mism_prob, ws);
    }
    return ll;
}

} // namespace haploloom
