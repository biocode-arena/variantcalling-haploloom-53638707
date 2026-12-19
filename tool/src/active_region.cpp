#include "active_region.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace haploloom {

std::vector<int> compute_hp_lengths(const std::string& seq) {
    const size_t n = seq.size();
    std::vector<int> hp(n, 1);
    size_t i = 0;
    while (i < n) {
        char c = seq[i];
        size_t j = i + 1;
        while (j < n && seq[j] == c) ++j;
        int len = (c == 'N') ? 1 : static_cast<int>(j - i);
        for (size_t k = i; k < j; ++k) hp[k] = len;
        i = j;
    }
    return hp;
}

namespace {

// Extends [l, r) outward if boundary sits inside a homopolymer or short tandem repeat (period 1..4).
static void extend_through_repeats(const std::string& ref, int32_t& l, int32_t& r, int32_t min_l, int32_t max_r) {
    const int32_t n = static_cast<int32_t>(ref.size());
    min_l = std::max<int32_t>(0, min_l);
    max_r = std::min<int32_t>(n, max_r);

    // Extend left across homopolymer / STR up to 60bp extra.
    int32_t left_lim = std::max(min_l, l - 60);
    for (int p = 1; p <= 4; ++p) {
        while (l - p >= left_lim && l + p <= n && ref[l - p] == ref[l] && ref[l] != 'N') {
            bool match = true;
            for (int k = 0; k < p; ++k) {
                if (l - p + k < 0 || l + k >= n || ref[l - p + k] != ref[l + k]) {
                    match = false;
                    break;
                }
            }
            if (!match) break;
            l -= p;
        }
    }
    // Extend right across homopolymer / STR up to 60bp extra.
    int32_t right_lim = std::min(max_r, r + 60);
    for (int p = 1; p <= 4; ++p) {
        while (r + p <= right_lim && r - p >= 0 && ref[r - p] == ref[r] && ref[r] != 'N') {
            bool match = true;
            for (int k = 0; k < p; ++k) {
                if (r - p + k < 0 || r + k >= n || ref[r - p + k] != ref[r + k]) {
                    match = false;
                    break;
                }
            }
            if (!match) break;
            r += p;
        }
    }
}

static bool is_inside_repeat(const std::string& ref, int32_t pos) {
    const int32_t n = static_cast<int32_t>(ref.size());
    if (pos < 4 || pos + 4 >= n) return true;
    char c = ref[pos];
    if (c == 'N') return true;
    int run = 1;
    for (int i = pos - 1; i >= 0 && ref[i] == c; --i) ++run;
    for (int i = pos + 1; i < n && ref[i] == c; ++i) ++run;
    if (run >= 4) return true;
    // Check period 2..3
    for (int p = 2; p <= 3; ++p) {
        if (pos - p >= 0 && pos + p < n && ref[pos] == ref[pos - p] && ref[pos] == ref[pos + p]) {
            bool ok = true;
            for (int k = 1; k < p; ++k) {
                if (pos + k >= n || pos - p + k < 0 || ref[pos + k] != ref[pos - p + k]) ok = false;
            }
            if (ok) return true;
        }
    }
    return false;
}

} // namespace

std::vector<ActiveRegion> detect_active_regions(
    const std::string& ref_seq,
    int32_t chunk_start,
    int32_t chunk_end,
    const std::vector<ReadRecord>& reads,
    const CallerConfig& cfg) {
    const int32_t ref_len = static_cast<int32_t>(ref_seq.size());
    chunk_start = std::max<int32_t>(0, chunk_start);
    chunk_end = std::min<int32_t>(ref_len, chunk_end);
    if (chunk_end <= chunk_start || reads.empty()) return {};

    // Scan slightly wider than [chunk_start, chunk_end) so variants near boundaries assemble identically.
    const int32_t margin = cfg.active_pad + cfg.asm_flank + cfg.active_merge_dist + 120;
    const int32_t scan_start = std::max<int32_t>(0, chunk_start - margin);
    const int32_t scan_end = std::min<int32_t>(ref_len, chunk_end + margin);
    const size_t span = static_cast<size_t>(scan_end - scan_start);

    std::vector<uint16_t> depth(span, 0);
    std::vector<uint16_t> mism(span, 0);
    std::vector<uint16_t> ins(span, 0);
    std::vector<uint16_t> del(span, 0);
    std::vector<uint16_t> clip(span, 0);
    std::vector<uint16_t> max_indel(span, 0);
    // Log10 likelihood sums for SNP activity (het vs hom-ref, hom-alt vs hom-ref).
    std::vector<float> ll_het(span, 0.0f);
    std::vector<float> ll_hom(span, 0.0f);
    // For hom-ref baseline, track sum of matching vs mismatching using capped error rate.
    const double p_err_floor = cfg.active_p_err;
    const float ll_match_het = static_cast<float>(std::log10(0.5)); // log10(0.5*(1-e) + 0.5*e/3) - log10(1-e)

    auto inc_u16 = [](uint16_t& x) { if (x < 65535u) ++x; };

    for (const ReadRecord& r : reads) {
        if (r.ref_end <= scan_start || r.ref_start >= scan_end) continue;
        int32_t rp = r.ref_start;
        int32_t qp = 0;
        const int32_t qlen = static_cast<int32_t>(r.seq.size());

        for (size_t ci = 0; ci < r.cigar.size(); ++ci) {
            const CigarOp& co = r.cigar[ci];
            if (co.op == 'M' || co.op == '=' || co.op == 'X') {
                int32_t len = static_cast<int32_t>(co.len);
                int32_t lo = std::max(0, scan_start - rp);
                int32_t hi = std::min(len, scan_end - rp);
                for (int32_t k = lo; k < hi; ++k) {
                    int32_t p = rp + k;
                    int32_t qi = qp + k;
                    if (qi >= qlen) break;
                    size_t idx = static_cast<size_t>(p - scan_start);
                    inc_u16(depth[idx]);
                    char rb = r.seq[qi];
                    char refb = ref_seq[p];
                    if (rb == 'N' || refb == 'N') continue;
                    double bq = static_cast<double>(std::min<uint8_t>(r.qual[qi], 28));
                    double e = std::max(p_err_floor, std::pow(10.0, -bq / 10.0));
                    e = std::min(e, 0.5);
                    if (rb != refb) {
                        if (r.qual[qi] >= 10) inc_u16(mism[idx]);
                        double p_ref = e / 3.0;
                        double p_het = 0.5 * (1.0 - e) + 0.5 * p_ref;
                        double p_hom = 1.0 - e;
                        ll_het[idx] += static_cast<float>(std::log10(p_het / p_ref));
                        ll_hom[idx] += static_cast<float>(std::log10(p_hom / p_ref));
                    } else {
                        double p_ref = 1.0 - e;
                        double p_hom = e / 3.0;
                        ll_het[idx] += ll_match_het;
                        ll_hom[idx] += static_cast<float>(std::log10(p_hom / p_ref));
                    }
                }
                rp += len;
                qp += len;
            } else if (co.op == 'I') {
                if (rp >= scan_start && rp < scan_end) {
                    size_t idx = static_cast<size_t>(rp - scan_start);
                    inc_u16(ins[idx]);
                    uint16_t il = static_cast<uint16_t>(std::min<uint32_t>(co.len, 200));
                    if (il > max_indel[idx]) max_indel[idx] = il;
                }
                qp += static_cast<int32_t>(co.len);
            } else if (co.op == 'D') {
                uint16_t dl = static_cast<uint16_t>(std::min<uint32_t>(co.len, 200));
                if (rp >= scan_start && rp < scan_end) {
                    size_t idx = static_cast<size_t>(rp - scan_start);
                    inc_u16(del[idx]);
                    if (dl > max_indel[idx]) max_indel[idx] = dl;
                }
                int32_t d_end = std::min(scan_end, rp + static_cast<int32_t>(co.len));
                int32_t d_beg = std::max(scan_start, rp);
                for (int32_t p = d_beg; p < d_end; ++p) {
                    inc_u16(depth[static_cast<size_t>(p - scan_start)]);
                }
                rp += static_cast<int32_t>(co.len);
            } else if (co.op == 'N') {
                rp += static_cast<int32_t>(co.len);
            } else if (co.op == 'S') {
                if (static_cast<int32_t>(co.len) >= cfg.active_min_clip_len) {
                    // Check clipped bases aren't pure low-quality junk.
                    int good = 0;
                    int end_q = std::min(qlen, qp + static_cast<int32_t>(co.len));
                    for (int qi = qp; qi < end_q; ++qi) {
                        if (r.qual[qi] >= 15 && r.seq[qi] != 'N') ++good;
                    }
                    if (good >= cfg.active_min_clip_len && rp >= scan_start && rp < scan_end) {
                        size_t idx = static_cast<size_t>(rp - scan_start);
                        inc_u16(clip[idx]);
                        uint16_t cl = static_cast<uint16_t>(std::min<uint32_t>(co.len, 80));
                        if (cl > max_indel[idx]) max_indel[idx] = cl;
                    }
                }
                qp += static_cast<int32_t>(co.len);
            }
        }
    }

    struct RawEvent {
        int32_t start;
        int32_t end;
        double score;
    };
    std::vector<RawEvent> events;

    const double snp_thresh = cfg.active_min_qual / 10.0; // convert Phred to log10 odds
    for (size_t i = 0; i < span; ++i) {
        int d = depth[i];
        int32_t pos = scan_start + static_cast<int32_t>(i);
        if (ref_seq[pos] == 'N') continue;
        // Require minimal coverage (at least 1 for hom-alt, 2 for general).
        if (d == 0 && ins[i] == 0 && clip[i] == 0) continue;

        double best_snp_ll = std::max(ll_het[i], ll_hom[i]);
        bool active = false;
        double score = 0.0;

        if (best_snp_ll >= snp_thresh && (mism[i] >= 2 || (d <= 3 && mism[i] >= 1))) {
            active = true;
            score = std::max(score, best_snp_ll * 10.0);
        } else if (mism[i] >= 2 && d > 0 && static_cast<double>(mism[i]) / d >= 0.10) {
            active = true;
            score = std::max(score, 10.0 * static_cast<double>(mism[i]));
        }

        int denom = std::max(1, d);
        if (ins[i] >= cfg.active_min_indel_count &&
            static_cast<double>(ins[i]) / denom >= cfg.active_min_indel_frac) {
            active = true;
            score = std::max(score, 15.0 + ins[i] * 3.0);
        } else if (d <= 5 && ins[i] >= 1 && static_cast<double>(ins[i]) / denom >= 0.25) {
            active = true;
            score = std::max(score, 14.0);
        }

        if (del[i] >= cfg.active_min_indel_count &&
            static_cast<double>(del[i]) / denom >= cfg.active_min_indel_frac) {
            active = true;
            score = std::max(score, 15.0 + del[i] * 3.0);
        } else if (d <= 5 && del[i] >= 1 && static_cast<double>(del[i]) / denom >= 0.25) {
            active = true;
            score = std::max(score, 14.0);
        }

        if (clip[i] >= cfg.active_min_clip_count &&
            static_cast<double>(clip[i]) / denom >= cfg.active_min_clip_frac) {
            active = true;
            score = std::max(score, 12.0 + clip[i] * 2.0);
        }

        if (active) {
            int pad = std::max(cfg.active_pad, static_cast<int>(max_indel[i]) + 20);
            int32_t s = std::max<int32_t>(0, pos - pad);
            int32_t e = std::min<int32_t>(ref_len, pos + 1 + static_cast<int32_t>(max_indel[i]) + pad);
            events.push_back(RawEvent{s, e, score});
        }
    }

    if (events.empty()) return {};

    // Merge overlapping active core windows.
    std::vector<ActiveRegion> merged;
    merged.push_back(ActiveRegion{events[0].start, events[0].end, events[0].start, events[0].end, events[0].score});
    for (size_t i = 1; i < events.size(); ++i) {
        if (events[i].start <= merged.back().core_end) {
            if (events[i].end > merged.back().core_end) merged.back().core_end = events[i].end;
            if (events[i].score > merged.back().max_score) merged.back().max_score = events[i].score;
        } else {
            merged.push_back(ActiveRegion{events[i].start, events[i].end, events[i].start, events[i].end, events[i].score});
        }
    }

    // Extend core boundaries across overlapping repeats, then split overly long cores at quiet non-repeat positions.
    std::vector<ActiveRegion> result;
    for (ActiveRegion reg : merged) {
        extend_through_repeats(ref_seq, reg.core_start, reg.core_end, 0, ref_len);

        while (reg.core_end - reg.core_start > cfg.active_max_len) {
            int32_t lo = reg.core_start + cfg.active_max_len / 2;
            int32_t hi = std::min(reg.core_end - cfg.active_pad, reg.core_start + cfg.active_max_len);
            if (hi <= lo) break;

            int32_t best_pos = (lo + hi) / 2;
            int best_penalty = 1e9;
            for (int32_t p = lo; p <= hi; ++p) {
                size_t idx = (p >= scan_start && p < scan_end) ? static_cast<size_t>(p - scan_start) : 0;
                int pen = 0;
                if (p >= scan_start && p < scan_end) {
                    pen = mism[idx] * 20 + ins[idx] * 50 + del[idx] * 50 + clip[idx] * 30;
                }
                if (is_inside_repeat(ref_seq, p)) pen += 500;
                if (pen < best_penalty) {
                    best_penalty = pen;
                    best_pos = p;
                    if (pen == 0) break;
                }
            }
            ActiveRegion left = reg;
            left.core_end = best_pos;
            result.push_back(left);
            reg.core_start = best_pos;
        }
        result.push_back(reg);
    }

    // Eliminate any core overlaps created by repeat extension by splitting at midpoint.
    for (size_t i = 1; i < result.size(); ++i) {
        if (result[i].core_start < result[i - 1].core_end) {
            int32_t mid = result[i].core_start + (result[i - 1].core_end - result[i].core_start) / 2;
            result[i - 1].core_end = mid;
            result[i].core_start = mid;
        }
    }

    // Add assembly/PairHMM flanking anchors around each core, then extend flanks through repeats.
    std::vector<ActiveRegion> filtered;
    for (ActiveRegion r : result) {
        if (r.core_end <= r.core_start) continue;
        r.start = std::max<int32_t>(0, r.core_start - cfg.asm_flank);
        r.end = std::min<int32_t>(ref_len, r.core_end + cfg.asm_flank);
        extend_through_repeats(ref_seq, r.start, r.end, 0, ref_len);
        if (r.core_end > chunk_start && r.core_start < chunk_end) {
            filtered.push_back(r);
        }
    }
    return filtered;
}

} // namespace haploloom
