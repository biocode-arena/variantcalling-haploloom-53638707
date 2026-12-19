#include "genotyper.hpp"
#include "active_region.hpp"
#include "pairhmm.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>

namespace haploloom {
namespace {

static constexpr double LN10 = 2.30258509299404568402;
static constexpr double LOG10_E = 0.43429448190325182765;
static constexpr double LOG_HALF = -0.69314718055994530942;

static double log_sum_exp(double a, double b) {
    if (!std::isfinite(a)) return b;
    if (!std::isfinite(b)) return a;
    if (a < b) std::swap(a, b);
    return a + std::log1p(std::exp(b - a));
}

static double log_factorial(int n) {
    static const std::vector<double> lf = []() {
        std::vector<double> v(1024, 0.0);
        for (int i = 1; i < 1024; ++i) v[i] = v[i - 1] + std::log(static_cast<double>(i));
        return v;
    }();
    if (n < 1024) return lf[n];
    return std::lgamma(static_cast<double>(n + 1));
}

static double hypergeom_prob(int a, int b, int c, int d) {
    int n = a + b + c + d;
    double lp = log_factorial(a + b) + log_factorial(c + d) +
                log_factorial(a + c) + log_factorial(b + d) -
                (log_factorial(n) + log_factorial(a) + log_factorial(b) +
                 log_factorial(c) + log_factorial(d));
    return std::exp(lp);
}

static double fisher_strand_bias_phred(int ref_fwd, int ref_rev, int alt_fwd, int alt_rev) {
    int a = ref_fwd, b = ref_rev, c = alt_fwd, d = alt_rev;
    int r1 = a + b, r2 = c + d, c1 = a + c;
    if (r1 == 0 || r2 == 0 || c1 == 0 || (b + d) == 0) return 0.0;
    int total = r1 + r2;
    if (total > 200) {
        double sc = 200.0 / total;
        a = static_cast<int>(std::round(a * sc));
        b = static_cast<int>(std::round(b * sc));
        c = static_cast<int>(std::round(c * sc));
        d = static_cast<int>(std::round(d * sc));
        r1 = a + b;
        r2 = c + d;
        c1 = a + c;
    }
    double p_obs = hypergeom_prob(a, b, c, d);
    double p_sum = 0.0;
    int lo = std::max(0, c1 - r2);
    int hi = std::min(r1, c1);
    for (int x = lo; x <= hi; ++x) {
        double px = hypergeom_prob(x, r1 - x, c1 - x, r2 - (c1 - x));
        if (px <= p_obs * (1.0 + 1e-12)) p_sum += px;
    }
    p_sum = std::clamp(p_sum, 1e-300, 1.0);
    return std::min(999.0, -10.0 * std::log10(p_sum));
}

static double strand_odds_ratio(int ref_fwd, int ref_rev, int alt_fwd, int alt_rev) {
    double x1 = static_cast<double>(ref_fwd) + 1.0;
    double x2 = static_cast<double>(ref_rev) + 1.0;
    double y1 = static_cast<double>(alt_fwd) + 1.0;
    double y2 = static_cast<double>(alt_rev) + 1.0;
    double r = (x1 * y2) / (x2 * y1);
    double sym = r + 1.0 / r;
    double ref_ratio = std::min(x1, x2) / std::max(x1, x2);
    double alt_ratio = std::min(y1, y2) / std::max(y1, y2);
    double sor = std::log(sym) + std::log(ref_ratio) - std::log(alt_ratio);
    return std::max(0.0, sor);
}

static double single_allele_log_prior(const std::string& ref, const std::string& alt, bool is_hom, const CallerConfig& cfg) {
    if (ref == alt) return 0.0;
    if (ref.size() != alt.size()) {
        int len_diff = std::abs(static_cast<int>(alt.size()) - static_cast<int>(ref.size()));
        double base = is_hom ? cfg.prior_hom_indel : cfg.prior_het_indel;
        return (base + cfg.prior_indel_len_pen * std::max(0, len_diff - 1)) * LN10;
    }
    int diffs = 0;
    for (size_t i = 0; i < ref.size(); ++i) {
        if (ref[i] != alt[i]) ++diffs;
    }
    if (diffs <= 1) {
        return (is_hom ? cfg.prior_hom_snp : cfg.prior_het_snp) * LN10;
    }
    return ((is_hom ? cfg.prior_hom_snp : cfg.prior_het_snp) + (-0.3) * (diffs - 1)) * LN10;
}

static double site_pair_log_prior(const std::string& ref, const std::string& a1, const std::string& a2, int i, int j, const CallerConfig& cfg) {
    if (i == 0 && j == 0) return 0.0;
    if (i == j) return single_allele_log_prior(ref, a1, true, cfg);
    if (i == 0) return single_allele_log_prior(ref, a2, false, cfg);
    if (j == 0) return single_allele_log_prior(ref, a1, false, cfg);
    return single_allele_log_prior(ref, a1, false, cfg) +
           single_allele_log_prior(ref, a2, false, cfg) +
           cfg.prior_multiallelic_adj * LN10;
}

static void normalize_multiallelic(
    int32_t& pos,
    std::string& ref,
    std::vector<std::string>& alts,
    const std::string& full_ref) {
    auto all_share_last = [&]() -> bool {
        if (ref.empty()) return false;
        char c = ref.back();
        for (const auto& a : alts) if (a.empty() || a.back() != c) return false;
        return true;
    };
    auto any_len_one = [&]() -> bool {
        if (ref.size() <= 1) return true;
        for (const auto& a : alts) if (a.size() <= 1) return true;
        return false;
    };
    while (all_share_last()) {
        if (any_len_one()) {
            if (pos <= 0) break;
            --pos;
            char prev = full_ref[static_cast<size_t>(pos)];
            ref.pop_back();
            ref.insert(ref.begin(), prev);
            for (auto& a : alts) {
                a.pop_back();
                a.insert(a.begin(), prev);
            }
        } else {
            ref.pop_back();
            for (auto& a : alts) a.pop_back();
        }
    }
    while (!any_len_one()) {
        char c = ref[0];
        bool same = true;
        for (const auto& a : alts) if (a[0] != c) { same = false; break; }
        if (!same) break;
        ++pos;
        ref.erase(0, 1);
        for (auto& a : alts) a.erase(0, 1);
    }
}

static bool hap_seq_over_span(
    const Haplotype& h,
    const std::string& full_ref,
    int32_t u_start,
    int32_t u_end,
    std::string& out_seq) {
    std::vector<VariantAllele> inside;
    for (const VariantAllele& ev : h.events) {
        int32_t ee = ev.pos + static_cast<int32_t>(ev.ref.size());
        if (ev.pos < u_end && ee > u_start) {
            if (ev.pos < u_start || ee > u_end) return false;
            inside.push_back(ev);
        }
    }
    if (inside.empty()) {
        out_seq = full_ref.substr(static_cast<size_t>(u_start), static_cast<size_t>(u_end - u_start));
        return true;
    }
    std::sort(inside.begin(), inside.end());
    out_seq.clear();
    int32_t cur = u_start;
    for (const VariantAllele& ev : inside) {
        int32_t ee = ev.pos + static_cast<int32_t>(ev.ref.size());
        if (ev.pos < cur) return false;
        out_seq.append(full_ref, static_cast<size_t>(cur), static_cast<size_t>(ev.pos - cur));
        out_seq.append(ev.alt);
        cur = ee;
    }
    out_seq.append(full_ref, static_cast<size_t>(cur), static_cast<size_t>(u_end - cur));
    return true;
}

static bool frag_covers_locus(const Fragment& f, int32_t pos, int32_t end, int& dist_from_edge) {
    if (f.ref_start > pos || f.ref_end < end) return false;
    int d_left = pos - f.ref_start;
    int d_right = f.ref_end - end;
    dist_from_edge = std::min(d_left, d_right);
    return true;
}

} // namespace

std::vector<VcfRecord> genotype_active_region(
    const std::string& full_ref,
    int32_t core_start,
    int32_t core_end,
    int32_t reg_start,
    int32_t reg_end,
    const std::vector<Haplotype>& assembled_haps,
    const std::vector<Fragment>& fragments,
    const CallerConfig& cfg) {
    if (assembled_haps.size() < 2 || fragments.empty()) return {};
    const int32_t ref_hap_len = reg_end - reg_start;

    std::vector<HapModel> models;
    models.reserve(assembled_haps.size());
    for (const Haplotype& h : assembled_haps) {
        models.push_back(build_hap_model(h.seq, cfg));
    }

    const size_t n_reads = fragments.size();
    const size_t n_haps_all = assembled_haps.size();
    std::vector<std::vector<double>> ll_all(n_reads, std::vector<double>(n_haps_all, 0.0));

    const double log_outlier = std::log(std::max(1e-12, cfg.read_outlier_prob));
    PairHmmWorkspace ws;
    for (size_t r = 0; r < n_reads; ++r) {
        const Fragment& f = fragments[r];
        double best_ll = -std::numeric_limits<double>::infinity();
        for (size_t h = 0; h < n_haps_all; ++h) {
            double v = pairhmm_log_likelihood(f, models[h], reg_start, ref_hap_len, cfg, &ws);
            ll_all[r][h] = v;
            if (v > best_ll) best_ll = v;
        }
        if (!std::isfinite(best_ll)) {
            std::fill(ll_all[r].begin(), ll_all[r].end(), 0.0);
            continue;
        }
        double p_map = std::pow(10.0, -(static_cast<double>(f.mapq) + cfg.mapq_cap_offset) / 10.0);
        p_map = std::clamp(p_map, 0.0, 0.99);
        double floor_rel = log_sum_exp(log_outlier, (p_map > 0.0) ? std::log(p_map) : -1e300);
        double floor_ll = best_ll + floor_rel;
        for (size_t h = 0; h < n_haps_all; ++h) {
            double v = ll_all[r][h];
            if (!std::isfinite(v) || v < floor_ll) v = floor_ll;
            ll_all[r][h] = v - best_ll;
        }
    }

    std::vector<size_t> sel;
    sel.push_back(0);
    if (n_haps_all <= static_cast<size_t>(cfg.max_eval_haplotypes)) {
        for (size_t h = 1; h < n_haps_all; ++h) sel.push_back(h);
    } else {
        std::vector<double> hap_score(n_haps_all, 0.0);
        std::vector<int> best_cnt(n_haps_all, 0);
        for (size_t r = 0; r < n_reads; ++r) {
            double best = ll_all[r][0];
            for (size_t h = 1; h < n_haps_all; ++h) {
                if (ll_all[r][h] > best) best = ll_all[r][h];
            }
            for (size_t h = 1; h < n_haps_all; ++h) {
                if (ll_all[r][h] >= best - 0.1) ++best_cnt[h];
                hap_score[h] += std::max(ll_all[r][h], -25.0);
            }
        }
        std::vector<size_t> order(n_haps_all - 1);
        std::iota(order.begin(), order.end(), 1);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            if (best_cnt[a] != best_cnt[b]) return best_cnt[a] > best_cnt[b];
            if (hap_score[a] != hap_score[b]) return hap_score[a] > hap_score[b];
            return assembled_haps[a].seq < assembled_haps[b].seq;
        });
        size_t keep = static_cast<size_t>(cfg.max_eval_haplotypes - 1);
        for (size_t k = 0; k < order.size() && k < keep; ++k) sel.push_back(order[k]);
    }

    const size_t K = sel.size();

    std::vector<double> hap_best_reads(K, 0.0);
    for (size_t r = 0; r < n_reads; ++r) {
        double best = ll_all[r][sel[0]];
        double worst = best;
        for (size_t k = 1; k < K; ++k) {
            double v = ll_all[r][sel[k]];
            if (v > best) best = v;
            if (v < worst) worst = v;
        }
        // Skip completely uninformative reads so they do not inflate phantom repeat alleles.
        if (best - worst < 0.25) continue;
        int n_tied = 0;
        for (size_t k = 0; k < K; ++k) {
            if (ll_all[r][sel[k]] >= best - 0.25) ++n_tied;
        }
        if (n_tied > 0) {
            double w = 1.0 / static_cast<double>(n_tied);
            for (size_t k = 0; k < K; ++k) {
                if (ll_all[r][sel[k]] >= best - 0.25) hap_best_reads[k] += w;
            }
        }
    }

    std::map<VariantAllele, double> ev_support;
    for (size_t k = 1; k < K; ++k) {
        if (hap_best_reads[k] <= 0.0) continue;
        for (const VariantAllele& ev : assembled_haps[sel[k]].events) {
            ev_support[ev] += hap_best_reads[k];
        }
    }
    if (ev_support.empty()) return {};

    std::vector<VariantAllele> cand_events;
    cand_events.reserve(ev_support.size());
    for (const auto& [ev, sup] : ev_support) {
        if (ev.pos >= 0 && ev.pos + static_cast<int32_t>(ev.ref.size()) <= static_cast<int32_t>(full_ref.size())) {
            if (n_reads >= 12 && sup < 1.0 && ev.ref.size() > 10) continue;
            cand_events.push_back(ev);
        }
    }
    if (cand_events.empty()) return {};
    std::sort(cand_events.begin(), cand_events.end());

    struct LocusSpan {
        int32_t start;
        int32_t end;
    };
    std::vector<LocusSpan> loci;
    {
        int32_t u_s = cand_events[0].pos;
        int32_t u_e = u_s + static_cast<int32_t>(cand_events[0].ref.size());
        for (size_t i = 1; i < cand_events.size(); ++i) {
            int32_t ns = cand_events[i].pos;
            int32_t ne = ns + static_cast<int32_t>(cand_events[i].ref.size());
            if (ns < u_e || ns == u_s) {
                if (ne > u_e) u_e = ne;
            } else {
                loci.push_back(LocusSpan{u_s, u_e});
                u_s = ns;
                u_e = ne;
            }
        }
        loci.push_back(LocusSpan{u_s, u_e});
    }

    std::vector<VcfRecord> out;
    out.reserve(loci.size());

    for (const LocusSpan& loc : loci) {
        if (loc.end <= core_start || loc.start >= core_end) continue;
        std::string ref_span = full_ref.substr(static_cast<size_t>(loc.start), static_cast<size_t>(loc.end - loc.start));

        std::vector<std::string> hap_seq_loc(K);
        std::vector<uint8_t> hap_valid_loc(K, 0);
        std::map<std::string, double> alt_read_sup;
        for (size_t k = 0; k < K; ++k) {
            if (hap_seq_over_span(assembled_haps[sel[k]], full_ref, loc.start, loc.end, hap_seq_loc[k])) {
                hap_valid_loc[k] = 1;
                if (hap_seq_loc[k] != ref_span) {
                    alt_read_sup[hap_seq_loc[k]] += hap_best_reads[k];
                }
            }
        }
        if (alt_read_sup.empty()) continue;

        std::vector<std::pair<std::string, double>> ranked_alts(alt_read_sup.begin(), alt_read_sup.end());
        std::sort(ranked_alts.begin(), ranked_alts.end(), [](const auto& a, const auto& b) {
            if (a.second != b.second) return a.second > b.second;
            return a.first < b.first;
        });
        if (ranked_alts.size() > 6) ranked_alts.resize(6);

        std::vector<std::string> alleles;
        alleles.reserve(1 + ranked_alts.size());
        alleles.push_back(ref_span);
        std::unordered_map<std::string, int> allele_to_idx;
        allele_to_idx[ref_span] = 0;
        for (const auto& [aseq, sup] : ranked_alts) {
            (void)sup;
            allele_to_idx[aseq] = static_cast<int>(alleles.size());
            alleles.push_back(aseq);
        }
        const size_t n_al = alleles.size();

        std::vector<int> hap_allele(K, -1);
        for (size_t k = 0; k < K; ++k) {
            if (!hap_valid_loc[k]) continue;
            auto it = allele_to_idx.find(hap_seq_loc[k]);
            if (it != allele_to_idx.end()) hap_allele[k] = it->second;
        }

        bool has_ref_hap = false;
        for (size_t k = 0; k < K; ++k) if (hap_allele[k] == 0) has_ref_hap = true;
        if (!has_ref_hap) continue;

        bool has_indel_loc = false;
        for (size_t a = 1; a < n_al; ++a) {
            if (alleles[a].size() != ref_span.size()) { has_indel_loc = true; break; }
        }

        std::vector<std::vector<double>> read_al_ll;
        std::vector<size_t> read_indices;
        read_al_ll.reserve(n_reads);
        read_indices.reserve(n_reads);

        for (size_t r = 0; r < n_reads; ++r) {
            const Fragment& f = fragments[r];
            bool phys_cov = (f.ref_start <= loc.start && f.ref_end >= loc.end);
            bool near_cov = has_indel_loc && (f.ref_start < loc.end && f.ref_end > loc.start);
            if (!phys_cov && !near_cov) continue;

            std::vector<double> al_ll(n_al, -std::numeric_limits<double>::infinity());
            double r_best = -std::numeric_limits<double>::infinity();
            double r_worst = std::numeric_limits<double>::infinity();
            for (size_t k = 0; k < K; ++k) {
                int al = hap_allele[k];
                if (al < 0) continue;
                double v = ll_all[r][sel[k]];
                if (v > al_ll[al]) al_ll[al] = v;
            }
            bool ok = true;
            for (size_t a = 0; a < n_al; ++a) {
                if (!std::isfinite(al_ll[a])) { ok = false; break; }
                if (al_ll[a] > r_best) r_best = al_ll[a];
                if (al_ll[a] < r_worst) r_worst = al_ll[a];
            }
            if (!ok) continue;
            if (!phys_cov && (r_best - r_worst) < 0.15) continue;

            for (size_t a = 0; a < n_al; ++a) al_ll[a] -= r_best;
            read_al_ll.push_back(std::move(al_ll));
            read_indices.push_back(r);
        }
        if (read_al_ll.empty()) continue;

        // Deduplicate overlapping mates sharing qname_hash at this locus without fabricating sequences:
        // keep the single mate with strongest allele discrimination (ll_range) at this locus.
        if (cfg.dedup_overlapping_mates && read_indices.size() >= 2) {
            std::unordered_map<uint64_t, size_t> best_for_qname;
            best_for_qname.reserve(read_indices.size() * 2);
            std::vector<uint8_t> keep(read_indices.size(), 1);
            for (size_t ri = 0; ri < read_indices.size(); ++ri) {
                uint64_t qh = fragments[read_indices[ri]].qname_hash;
                if (qh == 0) continue;
                double min_v = *std::min_element(read_al_ll[ri].begin(), read_al_ll[ri].end());
                double range = -min_v; // since best is shifted to 0
                auto it = best_for_qname.find(qh);
                if (it == best_for_qname.end()) {
                    best_for_qname.emplace(qh, ri);
                } else {
                    size_t prev = it->second;
                    double prev_min = *std::min_element(read_al_ll[prev].begin(), read_al_ll[prev].end());
                    double prev_range = -prev_min;
                    if (range > prev_range + 1e-6) {
                        keep[prev] = 0;
                        it->second = ri;
                    } else {
                        keep[ri] = 0;
                    }
                }
            }
            std::vector<std::vector<double>> f_ll;
            std::vector<size_t> f_idx;
            f_ll.reserve(read_indices.size());
            f_idx.reserve(read_indices.size());
            for (size_t ri = 0; ri < read_indices.size(); ++ri) {
                if (keep[ri]) {
                    f_ll.push_back(std::move(read_al_ll[ri]));
                    f_idx.push_back(read_indices[ri]);
                }
            }
            read_al_ll = std::move(f_ll);
            read_indices = std::move(f_idx);
        }

        std::vector<std::vector<double>> gl(n_al, std::vector<double>(n_al, -std::numeric_limits<double>::infinity()));
        double log_z = -std::numeric_limits<double>::infinity();
        double best_gl = -std::numeric_limits<double>::infinity();
        size_t best_a = 0, best_b = 0;

        for (size_t a = 0; a < n_al; ++a) {
            for (size_t b = a; b < n_al; ++b) {
                double ll = 0.0;
                if (a == b) {
                    for (const auto& rl : read_al_ll) ll += rl[a];
                } else {
                    for (const auto& rl : read_al_ll) ll += LOG_HALF + log_sum_exp(rl[a], rl[b]);
                }
                double lp = ll + site_pair_log_prior(ref_span, alleles[a], alleles[b], static_cast<int>(a), static_cast<int>(b), cfg);
                gl[a][b] = lp;
                log_z = log_sum_exp(log_z, lp);
                if (lp > best_gl) {
                    best_gl = lp;
                    best_a = a;
                    best_b = b;
                }
            }
        }

        if (best_a == 0 && best_b == 0) continue;

        double qual = 999.0;
        if (std::isfinite(gl[0][0])) {
            qual = std::clamp(-10.0 * (gl[0][0] - log_z) * LOG10_E, 0.0, 999.0);
        }
        double second_gl = -std::numeric_limits<double>::infinity();
        for (size_t a = 0; a < n_al; ++a) {
            for (size_t b = a; b < n_al; ++b) {
                if (a == best_a && b == best_b) continue;
                if (gl[a][b] > second_gl) second_gl = gl[a][b];
            }
        }
        int gq = 99;
        if (std::isfinite(second_gl)) {
            gq = static_cast<int>(std::clamp(std::round((best_gl - second_gl) * LOG10_E * 10.0), 0.0, 99.0));
        }

        int32_t rec_pos = loc.start;
        std::string rec_ref = ref_span;
        std::vector<std::string> rec_alts;
        std::vector<int> emitted_al_idx;
        emitted_al_idx.push_back(0);
        int gt0 = 0, gt1 = 0;

        if (best_a == best_b) {
            VariantAllele va = normalize_allele(loc.start, ref_span, alleles[best_a], full_ref);
            rec_pos = va.pos;
            rec_ref = va.ref;
            rec_alts = {va.alt};
            emitted_al_idx.push_back(static_cast<int>(best_a));
            gt0 = 1;
            gt1 = 1;
        } else if (best_a == 0) {
            VariantAllele va = normalize_allele(loc.start, ref_span, alleles[best_b], full_ref);
            rec_pos = va.pos;
            rec_ref = va.ref;
            rec_alts = {va.alt};
            emitted_al_idx.push_back(static_cast<int>(best_b));
            gt0 = 0;
            gt1 = 1;
        } else {
            rec_alts = {alleles[best_a], alleles[best_b]};
            normalize_multiallelic(rec_pos, rec_ref, rec_alts, full_ref);
            emitted_al_idx.push_back(static_cast<int>(best_a));
            emitted_al_idx.push_back(static_cast<int>(best_b));
            gt0 = 1;
            gt1 = 2;
        }

        if (rec_pos < core_start || rec_pos >= core_end) continue;
        int32_t rec_end = rec_pos + static_cast<int32_t>(rec_ref.size());
        if (rec_pos < 0 || rec_end > static_cast<int32_t>(full_ref.size())) continue;
        if (full_ref.compare(static_cast<size_t>(rec_pos), rec_ref.size(), rec_ref) != 0) continue;

        const size_t n_emit = emitted_al_idx.size();
        std::vector<int> ad(n_emit, 0), ad_fwd(n_emit, 0), ad_rev(n_emit, 0), alt_edge(n_emit, 0);
        int dp = 0;
        double mq_sq_sum = 0.0, alt_mq_sum = 0.0, ref_mq_sum = 0.0;
        int alt_mq_cnt = 0, ref_mq_cnt = 0;

        for (size_t ri = 0; ri < read_al_ll.size(); ++ri) {
            const Fragment& f = fragments[read_indices[ri]];
            const auto& rl = read_al_ll[ri];
            // Check whether fragment is actually informative between emitted alleles.
            double e_best = rl[emitted_al_idx[0]];
            double e_worst = e_best;
            int best_ea = 0;
            for (size_t ea = 1; ea < n_emit; ++ea) {
                double v = rl[emitted_al_idx[ea]];
                if (v > e_best + 1e-6) {
                    e_best = v;
                    best_ea = static_cast<int>(ea);
                }
                if (v < e_worst) e_worst = v;
            }
            ++dp;
            mq_sq_sum += static_cast<double>(f.mapq) * static_cast<double>(f.mapq);
            // Only assign to AD if the read actually discriminates alleles (> 0.05 nats),
            // avoiding inflating ref AD with uninformative repeat-edge fragments.
            if (e_best - e_worst >= 0.05) {
                ++ad[best_ea];
                if (f.has_fwd) ++ad_fwd[best_ea];
                if (f.has_rev) ++ad_rev[best_ea];
                if (best_ea > 0) {
                    alt_mq_sum += f.mapq;
                    ++alt_mq_cnt;
                    int dist_edge = 0;
                    if (frag_covers_locus(f, rec_pos, rec_end, dist_edge)) {
                        if (dist_edge <= cfg.edge_margin) ++alt_edge[best_ea];
                    } else {
                        ++alt_edge[best_ea];
                    }
                } else {
                    ref_mq_sum += f.mapq;
                    ++ref_mq_cnt;
                }
            }
        }

        double rms_mq = (dp > 0) ? std::sqrt(mq_sq_sum / dp) : 0.0;
        double mean_alt_mq = (alt_mq_cnt > 0) ? (alt_mq_sum / alt_mq_cnt) : rms_mq;
        double mean_ref_mq = (ref_mq_cnt > 0) ? (ref_mq_sum / ref_mq_cnt) : rms_mq;

        int total_alt_ad = 0, alt_fwd = 0, alt_rev = 0, total_alt_edge = 0;
        for (size_t ea = 1; ea < n_emit; ++ea) {
            total_alt_ad += ad[ea];
            alt_fwd += ad_fwd[ea];
            alt_rev += ad_rev[ea];
            total_alt_edge += alt_edge[ea];
        }
        int inf_dp = ad[0] + total_alt_ad;

        double fs = fisher_strand_bias_phred(ad_fwd[0], ad_rev[0], alt_fwd, alt_rev);
        double sor = strand_odds_ratio(ad_fwd[0], ad_rev[0], alt_fwd, alt_rev);
        double edge_frac = (total_alt_ad > 0) ? static_cast<double>(total_alt_edge) / total_alt_ad : 0.0;
        double ab = (inf_dp > 0) ? static_cast<double>(total_alt_ad) / inf_dp : 0.0;

        bool is_indel = false;
        for (const auto& alt : rec_alts) if (alt.size() != rec_ref.size()) is_indel = true;

        std::vector<std::string> flts;
        double q_min = is_indel ? cfg.min_indel_qual : cfg.min_snp_qual;
        if (qual < q_min) flts.push_back("LowQual");
        if (dp < cfg.min_dp && qual < 30.0) flts.push_back("LowDP");
        if (mean_alt_mq < cfg.min_mq) flts.push_back("LowMQ");
        if (mean_ref_mq >= 40.0 && mean_alt_mq < 22.0 && total_alt_ad >= 3) flts.push_back("LowMQ");

        double min_alt = is_indel ? cfg.min_alt_reads_indel : cfg.min_alt_reads_snp;
        if (total_alt_ad < min_alt && !(dp <= 3 && total_alt_ad >= 1 && qual >= 25.0)) {
            flts.push_back("LowAlt");
        }

        bool is_het = (gt0 == 0 && gt1 > 0);
        double min_ab = is_indel ? cfg.min_het_ab_indel : cfg.min_het_ab_snp;
        if (is_het && inf_dp >= 12 && ab < min_ab) {
            flts.push_back("LowAB");
        }

        double max_sor = is_indel ? cfg.max_sor_indel : cfg.max_sor_snp;
        double max_fs = is_indel ? cfg.max_fs_indel : cfg.max_fs_snp;
        if (ad_fwd[0] + ad_rev[0] >= 6 && alt_fwd + alt_rev >= 4) {
            int min_alt_str = std::min(alt_fwd, alt_rev);
            if (fs > max_fs) {
                flts.push_back("StrandBias");
            } else if (sor > 4.0 && fs > 20.0) {
                flts.push_back("StrandBias");
            } else if (!is_indel && (qual < 120.0 || min_alt_str <= 1) && sor > max_sor && fs > 15.0) {
                flts.push_back("StrandBias");
            }
        }

        if (total_alt_ad >= 3 && edge_frac > cfg.max_edge_frac && ad[0] >= 5 && !is_indel) {
            flts.push_back("ReadEdge");
        }

        VcfRecord rec;
        rec.pos = rec_pos;
        rec.ref = std::move(rec_ref);
        rec.alts = std::move(rec_alts);
        rec.qual = qual;
        rec.gq = gq;
        rec.dp = dp;
        rec.ad = std::move(ad);
        rec.ad_fwd = std::move(ad_fwd);
        rec.ad_rev = std::move(ad_rev);
        rec.sor = sor;
        rec.fs = fs;
        rec.mq = rms_mq;
        rec.rprs = edge_frac;
        rec.gt0 = gt0;
        rec.gt1 = gt1;
        rec.phased = false;
        rec.ps = -1;
        if (flts.empty()) {
            rec.filter = "PASS";
        } else {
            rec.filter.clear();
            for (size_t fi = 0; fi < flts.size(); ++fi) {
                if (fi > 0) rec.filter.push_back(';');
                rec.filter += flts[fi];
            }
        }
        out.push_back(std::move(rec));
    }
    return out;
}

} // namespace haploloom
