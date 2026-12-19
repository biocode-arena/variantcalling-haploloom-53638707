#include "assembler.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <queue>
#include <set>
#include <unordered_map>
#include <unordered_set>

namespace haploloom {
namespace {

static bool valid_dna_base(char c) {
    return c == 'A' || c == 'C' || c == 'G' || c == 'T';
}

static bool has_only_acgt(const std::string& s) {
    for (char c : s) if (!valid_dna_base(c)) return false;
    return true;
}

static uint64_t fnv1a_hash(const std::string& s) {
    uint64_t h = 14695981039346656037ULL;
    for (unsigned char c : s) {
        h ^= c;
        h *= 1099511628211ULL;
    }
    return h;
}

static bool is_lowbq_burst_read(const ReadRecord& r, const std::string& ref_seq, const CallerConfig& cfg) {
    if (cfg.max_lowbq_mismatches <= 0) return false;
    int32_t rp = r.ref_start;
    int32_t qp = 0;
    const int32_t qlen = static_cast<int32_t>(r.seq.size());
    const int32_t ref_len = static_cast<int32_t>(ref_seq.size());
    int low_mm = 0;
    int total_mm = 0;
    for (const CigarOp& co : r.cigar) {
        int32_t len = static_cast<int32_t>(co.len);
        if (co.op == 'M' || co.op == '=' || co.op == 'X') {
            for (int32_t k = 0; k < len && qp + k < qlen && rp + k < ref_len; ++k) {
                char rb = r.seq[qp + k];
                char refb = ref_seq[rp + k];
                if (valid_dna_base(rb) && valid_dna_base(refb) && rb != refb) {
                    ++total_mm;
                    if (r.qual[qp + k] <= 15) ++low_mm;
                }
            }
            rp += len;
            qp += len;
        } else if (co.op == 'I' || co.op == 'S') {
            qp += len;
        } else if (co.op == 'D' || co.op == 'N') {
            rp += len;
        }
    }
    return low_mm >= cfg.max_lowbq_mismatches && low_mm * 4 >= total_mm * 3;
}

// Compute a single read's slice overlapping [win_start, win_end) using its CIGAR.
// Preserves soft-clipped bases if the clip anchor sits inside [clip_lo, clip_hi).
static bool slice_read_to_window(
    const ReadRecord& r,
    int32_t win_start,
    int32_t win_end,
    int32_t clip_lo,
    int32_t clip_hi,
    Fragment& frag) {
    if (r.ref_end <= win_start || r.ref_start >= win_end) return false;
    const int32_t qlen = static_cast<int32_t>(r.seq.size());
    int32_t rp = r.ref_start;
    int32_t qp = 0;

    int32_t first_q = -1;
    int32_t last_q = -1;
    int32_t aligned_start = -1;
    int32_t aligned_end = -1;
    int left_clip = 0;
    int right_clip = 0;
    std::vector<int32_t> pos_map;
    pos_map.reserve(static_cast<size_t>(std::min(qlen, win_end - win_start + 128)));

    auto take_q = [&](int32_t qi, int32_t ref_p) {
        if (first_q == -1) first_q = qi;
        last_q = qi + 1;
        pos_map.push_back(ref_p);
    };

    for (size_t ci = 0; ci < r.cigar.size(); ++ci) {
        const CigarOp& co = r.cigar[ci];
        int32_t len = static_cast<int32_t>(co.len);
        if (co.op == 'M' || co.op == '=' || co.op == 'X') {
            int32_t lo = std::max(0, win_start - rp);
            int32_t hi = std::min(len, win_end - rp);
            if (hi > lo) {
                if (aligned_start == -1) aligned_start = rp + lo;
                aligned_end = rp + hi;
                for (int32_t k = lo; k < hi && qp + k < qlen; ++k) {
                    take_q(qp + k, rp + k);
                }
            }
            rp += len;
            qp += len;
        } else if (co.op == 'I') {
            if (rp >= win_start && rp < win_end) {
                for (int32_t k = 0; k < len && qp + k < qlen; ++k) {
                    take_q(qp + k, -1);
                }
            }
            qp += len;
        } else if (co.op == 'D' || co.op == 'N') {
            if (rp < win_end && rp + len > win_start) {
                if (aligned_start == -1) aligned_start = std::max(rp, win_start);
                aligned_end = std::min(rp + len, win_end);
            }
            rp += len;
        } else if (co.op == 'S') {
            if (rp >= clip_lo && rp <= clip_hi) {
                // Keep soft-clipped bases that may span an indel breakpoint.
                int32_t keep = std::min(len, 100);
                if (ci == 0) {
                    // Left soft-clip: take rightmost `keep` bases adjacent to anchor.
                    int32_t s0 = qp + (len - keep);
                    for (int32_t qi = s0; qi < qp + len && qi < qlen; ++qi) {
                        take_q(qi, -1);
                    }
                    left_clip = keep;
                } else {
                    // Right soft-clip: take leftmost `keep` bases adjacent to anchor.
                    for (int32_t qi = qp; qi < qp + keep && qi < qlen; ++qi) {
                        take_q(qi, -1);
                    }
                    right_clip = keep;
                }
            }
            qp += len;
        }
    }

    if (first_q == -1 || last_q <= first_q || aligned_start == -1) return false;
    if (last_q - first_q < 15) return false;

    // For short reads, ensure contiguous slice [first_q, last_q) matches pos_map length.
    // Build seq/qual directly from recorded indices if gaps occurred (shouldn't for contiguous cigar).
    frag.ref_start = aligned_start;
    frag.ref_end = aligned_end;
    frag.mapq = r.mapq;
    frag.has_fwd = !r.is_rev;
    frag.has_rev = r.is_rev;
    frag.is_merged_pair = false;
    frag.left_clip = static_cast<uint8_t>(std::min(left_clip, 255));
    frag.right_clip = static_cast<uint8_t>(std::min(right_clip, 255));

    // Reconstruct directly in case of soft-clip trimming at non-contiguous edge (just use [first_q, last_q)).
    frag.seq.assign(r.seq, static_cast<size_t>(first_q), static_cast<size_t>(last_q - first_q));
    frag.qual.assign(r.qual.begin() + first_q, r.qual.begin() + last_q);
    if (pos_map.size() == frag.seq.size()) {
        frag.read_pos_to_ref = std::move(pos_map);
    } else {
        frag.read_pos_to_ref.assign(frag.seq.size(), -1);
    }
    return true;
}

// ---------- Local De Bruijn Graph Assembler ----------

struct DbgEdge {
    int to = -1;
    int count = 0;
    bool is_ref = false;
    char base = 'A'; // last base of destination k-mer
};

struct DbgNode {
    std::string kmer;
    bool is_ref = false;
    int ref_pos = -1; // -1 if non-ref
    std::vector<DbgEdge> out;
    int in_deg = 0;
    int in_count = 0;
    int ref_out_idx = -1;
};

static std::vector<std::pair<std::string, int>> run_dbg_for_k(
    const std::string& ref_hap,
    const std::vector<Fragment>& frags,
    int k,
    const CallerConfig& cfg,
    bool& had_ref_cycle) {
    had_ref_cycle = false;
    const int L = static_cast<int>(ref_hap.size());
    if (k < 11 || L <= k + 10) return {};

    // Check reference uniqueness.
    std::unordered_map<std::string, int> node_map;
    node_map.reserve(static_cast<size_t>(L * 4));
    std::vector<DbgNode> nodes;
    nodes.reserve(static_cast<size_t>(L * 4));

    auto get_or_add = [&](const std::string& km, bool is_ref, int rpos) -> int {
        auto it = node_map.find(km);
        if (it != node_map.end()) return it->second;
        int id = static_cast<int>(nodes.size());
        DbgNode nd;
        nd.kmer = km;
        nd.is_ref = is_ref;
        nd.ref_pos = rpos;
        nodes.push_back(std::move(nd));
        node_map.emplace(nodes.back().kmer, id);
        return id;
    };

    auto add_edge = [&](int u, int v, bool is_ref, int w) {
        if (u == v) return;
        DbgNode& nu = nodes[u];
        for (size_t i = 0; i < nu.out.size(); ++i) {
            if (nu.out[i].to == v) {
                nu.out[i].count += w;
                if (is_ref) {
                    nu.out[i].is_ref = true;
                    nu.ref_out_idx = static_cast<int>(i);
                }
                nodes[v].in_count += w;
                return;
            }
        }
        DbgEdge e;
        e.to = v;
        e.count = w;
        e.is_ref = is_ref;
        e.base = nodes[v].kmer.back();
        if (is_ref) nu.ref_out_idx = static_cast<int>(nu.out.size());
        nu.out.push_back(e);
        ++nodes[v].in_deg;
        nodes[v].in_count += w;
    };

    // Add reference backbone.
    int prev = -1;
    int ref_src = -1;
    int ref_sink = -1;
    for (int i = 0; i + k <= L; ++i) {
        std::string km = ref_hap.substr(static_cast<size_t>(i), static_cast<size_t>(k));
        if (!has_only_acgt(km)) {
            had_ref_cycle = true;
            return {};
        }
        if (node_map.count(km)) {
            had_ref_cycle = true;
        }
        int id = get_or_add(km, true, i);
        if (i == 0) ref_src = id;
        if (i + k == L) ref_sink = id;
        if (prev != -1) add_edge(prev, id, true, 0);
        prev = id;
    }
    if (ref_src < 0 || ref_sink < 0 || ref_src == ref_sink) return {};
    if (had_ref_cycle) return {};

    // Add read k-mers (splitting at N or low base quality).
    for (const Fragment& f : frags) {
        if (f.mapq < cfg.min_mapq) continue;
        const int n = static_cast<int>(f.seq.size());
        int run_start = 0;
        while (run_start < n) {
            while (run_start < n && (!valid_dna_base(f.seq[run_start]) || f.qual[run_start] < cfg.min_kmer_bq)) {
                ++run_start;
            }
            int run_end = run_start;
            while (run_end < n && valid_dna_base(f.seq[run_end]) && f.qual[run_end] >= cfg.min_kmer_bq) {
                ++run_end;
            }
            if (run_end - run_start >= k + 1) {
                int pu = get_or_add(f.seq.substr(static_cast<size_t>(run_start), static_cast<size_t>(k)), false, -1);
                for (int j = run_start + 1; j + k <= run_end; ++j) {
                    int pv = get_or_add(f.seq.substr(static_cast<size_t>(j), static_cast<size_t>(k)), false, -1);
                    add_edge(pu, pv, false, 1);
                    pu = pv;
                }
            }
            run_start = run_end;
        }
    }

    // Determine dynamic prune threshold based on local fragment depth.
    int local_depth = static_cast<int>(frags.size());
    int min_prune = (local_depth >= 8) ? cfg.min_dbg_prune : 1;
    if (local_depth >= 40) {
        int frac_p = static_cast<int>(std::floor(local_depth * cfg.min_dbg_prune_frac));
        if (frac_p > min_prune) min_prune = frac_p;
    }

    // Compute active (non-pruned) edges; never prune reference edges.
    auto edge_ok = [&](const DbgEdge& e) -> bool {
        return e.is_ref || e.count >= min_prune;
    };

    // Recover dangling tails (soft-clipped breakpoints that don't yet reach ref sink).
    // Walk non-ref nodes with no valid outgoing edges and try matching their suffix (>= 7bp) to ref_hap.
    const int orig_node_count = static_cast<int>(nodes.size());
    std::vector<int> rev_in_deg(nodes.size(), 0);
    for (int u = 0; u < orig_node_count; ++u) {
        for (const DbgEdge& e : nodes[u].out) {
            if (edge_ok(e)) ++rev_in_deg[e.to];
        }
    }

    // Add dangling tail stitching guard: only stitch downstream (within 80bp), avoiding loopbacks.
    auto is_repetitive_probe = [](const std::string& p) -> bool {
        if (p.size() < 4) return true;
        bool p1 = true, p2 = true, p4 = (p.size() >= 8);
        for (size_t i = 1; i < p.size(); ++i) if (p[i] != p[0]) { p1 = false; break; }
        for (size_t i = 2; i < p.size(); ++i) if (p[i] != p[i & 1]) { p2 = false; break; }
        if (p4) {
            for (size_t i = 4; i < p.size(); ++i) if (p[i] != p[i & 3]) { p4 = false; break; }
        }
        return p1 || p2 || p4;
    };

    auto find_unique_ref_match = [&](const std::string& seq, int min_pos, int max_pos, bool match_suffix, int& out_ref_pos) -> bool {
        int max_ovl = std::min<int>(static_cast<int>(seq.size()), 18);
        for (int ovl = max_ovl; ovl >= 10; --ovl) {
            std::string probe = match_suffix ? seq.substr(seq.size() - ovl) : seq.substr(0, static_cast<size_t>(ovl));
            if (is_repetitive_probe(probe)) continue;
            int found_pos = -1;
            int hits = 0;
            int lo = std::max(0, min_pos);
            int hi = std::min(L - ovl, max_pos);
            for (int p = lo; p <= hi; ++p) {
                if (ref_hap.compare(static_cast<size_t>(p), static_cast<size_t>(ovl), probe) == 0) {
                    found_pos = p;
                    ++hits;
                    if (hits > 1) break;
                }
            }
            if (hits == 1) {
                out_ref_pos = match_suffix ? (found_pos + ovl) : found_pos;
                return true;
            }
            if (hits > 1) return false;
        }
        return false;
    };

    // Index ref k-mer nodes by position for fast stitching.
    std::vector<int> ref_node_at(static_cast<size_t>(L - k + 1), -1);
    for (int u = 0; u < orig_node_count; ++u) {
        if (nodes[u].is_ref && nodes[u].ref_pos >= 0 && nodes[u].ref_pos < static_cast<int>(ref_node_at.size())) {
            ref_node_at[nodes[u].ref_pos] = u;
        }
    }

    // Dangling tails: stitch into ref_hap downstream.
    int max_stitches = 12;
    for (int u = 0; u < orig_node_count && max_stitches > 0; ++u) {
        if (nodes[u].is_ref || u == ref_sink) continue;
        bool has_valid_out = false;
        for (const DbgEdge& e : nodes[u].out) {
            if (edge_ok(e)) { has_valid_out = true; break; }
        }
        if (has_valid_out || rev_in_deg[u] == 0) continue;

        int match_end = -1;
        // Anchor match near end of dangling kmer.
        if (find_unique_ref_match(nodes[u].kmer, 0, L, true, match_end)) {
            int target_ref_kpos = match_end - k;
            if (target_ref_kpos >= 0 && target_ref_kpos + k < L && target_ref_kpos < static_cast<int>(ref_node_at.size()) - 1) {
                // Create direct bridge into ref_node_at[target_ref_kpos + 1] via trailing bases.
                int target = ref_node_at[target_ref_kpos + 1];
                if (target >= 0 && target != u) {
                    add_edge(u, target, false, std::max(min_prune, nodes[u].in_count));
                    --max_stitches;
                }
            }
        }
    }

    // Dangling heads: stitch from ref_hap upstream.
    max_stitches = 12;
    for (int u = 0; u < orig_node_count && max_stitches > 0; ++u) {
        if (nodes[u].is_ref || u == ref_src) continue;
        if (rev_in_deg[u] > 0) continue;
        bool has_valid_out = false;
        for (const DbgEdge& e : nodes[u].out) {
            if (edge_ok(e)) { has_valid_out = true; break; }
        }
        if (!has_valid_out) continue;

        int match_start = -1;
        if (find_unique_ref_match(nodes[u].kmer, 0, L, false, match_start)) {
            if (match_start > 0 && match_start <= static_cast<int>(ref_node_at.size())) {
                int src_ref = ref_node_at[match_start - 1];
                if (src_ref >= 0 && src_ref != u) {
                    add_edge(src_ref, u, false, min_prune);
                    --max_stitches;
                }
            }
        }
    }

    // Check forward reachability to ref_sink so DFS only explores productive branches.
    std::vector<std::vector<int>> rev_adj(nodes.size());
    for (size_t u = 0; u < nodes.size(); ++u) {
        for (const DbgEdge& e : nodes[u].out) {
            if (edge_ok(e)) rev_adj[e.to].push_back(static_cast<int>(u));
        }
    }
    std::vector<uint8_t> can_reach_sink(nodes.size(), 0);
    {
        std::queue<int> q;
        can_reach_sink[ref_sink] = 1;
        q.push(ref_sink);
        while (!q.empty()) {
            int cur = q.front();
            q.pop();
            for (int p : rev_adj[cur]) {
                if (!can_reach_sink[p]) {
                    can_reach_sink[p] = 1;
                    q.push(p);
                }
            }
        }
    }
    if (!can_reach_sink[ref_src]) return {};

    // Priority-queue best-first search for top source-to-sink paths.
    // Prioritize paths with higher weakest non-ref edge support, then higher average non-ref support.
    struct SearchState {
        int node;
        int min_nonref;
        int sum_nonref;
        int n_nonref;
        std::string seq;
        bool operator<(const SearchState& o) const {
            if (min_nonref != o.min_nonref) return min_nonref < o.min_nonref;
            if (sum_nonref != o.sum_nonref) return sum_nonref < o.sum_nonref;
            return seq.size() > o.seq.size();
        }
    };

    // Wait: to handle stitched edges where node sequence jumps slightly to ref_node_at[pos+1],
    // only append the last base when edges are exact (k-1) overlaps; handle stitched edge directly.
    std::priority_queue<SearchState> pq;
    SearchState init;
    init.node = ref_src;
    init.min_nonref = 1000000;
    init.sum_nonref = 0;
    init.n_nonref = 0;
    init.seq = nodes[ref_src].kmer;
    pq.push(std::move(init));

    // Compute max observed indel/clip size so DBG does not spin into unsupported phantom repeat loops.
    int max_obs_diff = 16;
    for (const Fragment& f : frags) {
        if (f.left_clip > max_obs_diff) max_obs_diff = f.left_clip;
        if (f.right_clip > max_obs_diff) max_obs_diff = f.right_clip;
    }
    const int max_hap_len = L + std::min(120, max_obs_diff + 24);
    const int max_expansions = 10000;
    int expansions = 0;
    std::vector<int> node_visits(nodes.size(), 0);
    std::unordered_set<std::string> seen_seqs;
    std::vector<std::pair<std::string, int>> results;

    while (!pq.empty() && expansions < max_expansions &&
           static_cast<int>(results.size()) < cfg.max_dbg_haplotypes) {
        SearchState st = std::move(const_cast<SearchState&>(pq.top()));
        pq.pop();
        ++expansions;

        if (st.node == ref_sink) {
            if (seen_seqs.insert(st.seq).second) {
                int sup = (st.n_nonref == 0) ? 1000000 : st.min_nonref;
                results.emplace_back(std::move(st.seq), sup);
            }
            continue;
        }
        if (static_cast<int>(st.seq.size()) > max_hap_len) continue;
        // Limit visits per node to avoid exponential blowup in complex bubbles.
        if (++node_visits[st.node] > cfg.max_dbg_haplotypes * 2) continue;

        const DbgNode& nu = nodes[st.node];
        for (const DbgEdge& e : nu.out) {
            if (!edge_ok(e) || !can_reach_sink[e.to]) continue;
            // Verify k-1 overlap or stitched transition.
            std::string next_seq;
            if (nu.kmer.compare(1, static_cast<size_t>(k - 1), nodes[e.to].kmer, 0, static_cast<size_t>(k - 1)) == 0) {
                next_seq = st.seq;
                next_seq.push_back(e.base);
            } else {
                // Stitched dangling edge: append non-overlapping suffix of destination k-mer.
                int best_ovl = 0;
                for (int ovl = k - 1; ovl >= 1; --ovl) {
                    if (st.seq.size() >= static_cast<size_t>(ovl) &&
                        st.seq.compare(st.seq.size() - ovl, static_cast<size_t>(ovl), nodes[e.to].kmer, 0, static_cast<size_t>(ovl)) == 0) {
                        best_ovl = ovl;
                        break;
                    }
                }
                next_seq = st.seq;
                next_seq.append(nodes[e.to].kmer, static_cast<size_t>(best_ovl), static_cast<size_t>(k - best_ovl));
            }
            SearchState ns;
            ns.node = e.to;
            ns.seq = std::move(next_seq);
            if (e.is_ref) {
                ns.min_nonref = st.min_nonref;
                ns.sum_nonref = st.sum_nonref;
                ns.n_nonref = st.n_nonref;
            } else {
                ns.min_nonref = std::min(st.min_nonref, e.count);
                ns.sum_nonref = st.sum_nonref + e.count;
                ns.n_nonref = st.n_nonref + 1;
            }
            pq.push(std::move(ns));
        }
    }
    return results;
}

// ---------- CIGAR & Spanning Candidate Extraction ----------

struct CandEventStat {
    int count = 0;
    int fwd = 0;
    int rev = 0;
    int local_cov = 0;
    double bq_sum = 0.0;
};

static void extract_cigar_candidates(
    const std::string& full_ref,
    int32_t reg_start,
    int32_t reg_end,
    const std::vector<ReadRecord>& reads,
    const CallerConfig& cfg,
    std::vector<std::pair<VariantAllele, CandEventStat>>& out_cands,
    std::vector<std::pair<std::vector<VariantAllele>, int>>& out_cooccur) {
    std::map<VariantAllele, CandEventStat> stats;
    std::map<std::vector<VariantAllele>, int> read_combo_counts;
    const int32_t ref_len = static_cast<int32_t>(full_ref.size());

    // Coverage per position inside [reg_start, reg_end).
    std::vector<int> cov(static_cast<size_t>(reg_end - reg_start), 0);

    for (const ReadRecord& r : reads) {
        if (r.ref_end <= reg_start || r.ref_start >= reg_end) continue;
        int32_t rp = r.ref_start;
        int32_t qp = 0;
        const int32_t qlen = static_cast<int32_t>(r.seq.size());
        std::vector<VariantAllele> this_read_events;

        for (const CigarOp& co : r.cigar) {
            int32_t len = static_cast<int32_t>(co.len);
            if (co.op == 'M' || co.op == '=' || co.op == 'X') {
                int32_t lo = std::max(0, reg_start - rp);
                int32_t hi = std::min(len, reg_end - rp);
                for (int32_t k = lo; k < hi && qp + k < qlen; ++k) {
                    int32_t p = rp + k;
                    ++cov[static_cast<size_t>(p - reg_start)];
                    char rb = r.seq[qp + k];
                    char refb = full_ref[p];
                    uint8_t bq = r.qual[qp + k];
                    if (valid_dna_base(rb) && valid_dna_base(refb) && rb != refb && bq >= 12) {
                        VariantAllele va{p, std::string(1, refb), std::string(1, rb)};
                        auto& st = stats[va];
                        ++st.count;
                        if (r.is_rev) ++st.rev; else ++st.fwd;
                        st.bq_sum += bq;
                        this_read_events.push_back(std::move(va));
                    }
                }
                rp += len;
                qp += len;
            } else if (co.op == 'I') {
                if (rp > reg_start && rp < reg_end && len <= 100 && qp + len <= qlen) {
                    std::string ins_seq = r.seq.substr(static_cast<size_t>(qp), static_cast<size_t>(len));
                    if (has_only_acgt(ins_seq)) {
                        double bqs = 0.0;
                        for (int32_t k = 0; k < len; ++k) bqs += r.qual[qp + k];
                        double mean_bq = bqs / len;
                        if (mean_bq >= 10.0) {
                            char anchor = full_ref[rp - 1];
                            if (valid_dna_base(anchor)) {
                                VariantAllele va = normalize_allele(rp - 1, std::string(1, anchor), std::string(1, anchor) + ins_seq, full_ref);
                                if (va.pos >= reg_start && va.pos + static_cast<int32_t>(va.ref.size()) <= reg_end) {
                                    auto& st = stats[va];
                                    ++st.count;
                                    if (r.is_rev) ++st.rev; else ++st.fwd;
                                    st.bq_sum += mean_bq;
                                    this_read_events.push_back(std::move(va));
                                }
                            }
                        }
                    }
                }
                qp += len;
            } else if (co.op == 'D') {
                if (rp > reg_start && rp + len < reg_end && len <= 100 && rp + len <= ref_len) {
                    std::string del_ref = full_ref.substr(static_cast<size_t>(rp - 1), static_cast<size_t>(len + 1));
                    if (has_only_acgt(del_ref)) {
                        VariantAllele va = normalize_allele(rp - 1, del_ref, std::string(1, del_ref[0]), full_ref);
                        if (va.pos >= reg_start && va.pos + static_cast<int32_t>(va.ref.size()) <= reg_end) {
                            auto& st = stats[va];
                            ++st.count;
                            if (r.is_rev) ++st.rev; else ++st.fwd;
                            st.bq_sum += 25.0;
                            this_read_events.push_back(std::move(va));
                        }
                    }
                }
                int32_t dlo = std::max(reg_start, rp);
                int32_t dhi = std::min(reg_end, rp + len);
                for (int32_t p = dlo; p < dhi; ++p) ++cov[static_cast<size_t>(p - reg_start)];
                rp += len;
            } else if (co.op == 'N') {
                rp += len;
            } else if (co.op == 'S') {
                qp += len;
            }
        }

        if (this_read_events.size() >= 2 && this_read_events.size() <= 8) {
            std::sort(this_read_events.begin(), this_read_events.end());
            this_read_events.erase(std::unique(this_read_events.begin(), this_read_events.end()), this_read_events.end());
            // Check non-overlapping events on this read.
            bool ok = true;
            for (size_t i = 1; i < this_read_events.size(); ++i) {
                if (this_read_events[i - 1].pos + static_cast<int32_t>(this_read_events[i - 1].ref.size()) > this_read_events[i].pos) {
                    ok = false;
                    break;
                }
            }
            if (ok && this_read_events.size() >= 2) {
                ++read_combo_counts[this_read_events];
            }
        }
    }

    for (const auto& [va, st_in] : stats) {
        CandEventStat st = st_in;
        int32_t idx = std::clamp(va.pos - reg_start, 0, reg_end - reg_start - 1);
        int local_cov = std::max(1, cov[static_cast<size_t>(idx)]);
        st.local_cov = local_cov;
        double frac = static_cast<double>(st.count) / local_cov;
        bool pass = (st.count >= cfg.min_cigar_alt_count && frac >= cfg.min_cigar_alt_frac) ||
                    (local_cov <= 4 && st.count >= 1 && (st.bq_sum / st.count) >= 22.0);
        if (pass) out_cands.emplace_back(va, st);
    }

    std::sort(out_cands.begin(), out_cands.end(), [](const auto& a, const auto& b) {
        if (a.second.count != b.second.count) return a.second.count > b.second.count;
        return a.first < b.first;
    });

    for (const auto& [combo, cnt] : read_combo_counts) {
        if (cnt >= cfg.min_cigar_alt_count) {
            out_cooccur.emplace_back(combo, cnt);
        }
    }
    std::sort(out_cooccur.begin(), out_cooccur.end(), [](const auto& a, const auto& b) {
        if (a.second != b.second) return a.second > b.second;
        return a.first < b.first;
    });
}

static bool apply_events_to_ref_hap(
    const std::string& full_ref,
    int32_t reg_start,
    int32_t reg_end,
    const std::vector<VariantAllele>& events,
    std::string& out_seq) {
    out_seq.clear();
    int32_t cur = reg_start;
    for (const VariantAllele& va : events) {
        int32_t va_end = va.pos + static_cast<int32_t>(va.ref.size());
        if (va.pos < cur || va_end > reg_end) return false;
        out_seq.append(full_ref, static_cast<size_t>(cur), static_cast<size_t>(va.pos - cur));
        out_seq.append(va.alt);
        cur = va_end;
    }
    out_seq.append(full_ref, static_cast<size_t>(cur), static_cast<size_t>(reg_end - cur));
    return true;
}

static void extract_spanning_read_haplotypes(
    int32_t reg_start,
    int32_t reg_end,
    const std::vector<ReadRecord>& reads,
    const CallerConfig& cfg,
    std::vector<std::pair<std::string, int>>& out_spans) {
    std::unordered_map<std::string, int> counts;
    const int ref_len = reg_end - reg_start;

    for (const ReadRecord& r : reads) {
        if (r.ref_start > reg_start || r.ref_end < reg_end) continue;
        // Extract exact subsequence between ref pos reg_start and reg_end.
        int32_t rp = r.ref_start;
        int32_t qp = 0;
        const int32_t qlen = static_cast<int32_t>(r.seq.size());
        int32_t q_beg = -1, q_end = -1;
        for (const CigarOp& co : r.cigar) {
            int32_t len = static_cast<int32_t>(co.len);
            if (co.op == 'M' || co.op == '=' || co.op == 'X') {
                if (q_beg == -1 && rp + len > reg_start) {
                    q_beg = qp + std::max(0, reg_start - rp);
                }
                if (q_end == -1 && rp + len >= reg_end) {
                    q_end = qp + (reg_end - rp);
                    break;
                }
                rp += len;
                qp += len;
            } else if (co.op == 'I') {
                qp += len;
            } else if (co.op == 'D' || co.op == 'N') {
                if (q_beg == -1 && rp + len > reg_start) {
                    q_beg = qp;
                }
                if (q_end == -1 && rp + len >= reg_end) {
                    q_end = qp;
                    break;
                }
                rp += len;
            } else if (co.op == 'S') {
                qp += len;
            }
        }
        if (q_beg < 0 || q_end <= q_beg || q_end > qlen) continue;
        int slen = q_end - q_beg;
        if (slen > ref_len + 120 || slen < std::max(10, ref_len - 120)) continue;
        std::string sub = r.seq.substr(static_cast<size_t>(q_beg), static_cast<size_t>(slen));
        if (!has_only_acgt(sub)) continue;
        ++counts[std::move(sub)];
    }

    for (const auto& [seq, cnt] : counts) {
        if (cnt >= cfg.min_spanning_count) {
            out_spans.emplace_back(seq, cnt);
        }
    }
    std::sort(out_spans.begin(), out_spans.end(), [](const auto& a, const auto& b) {
        if (a.second != b.second) return a.second > b.second;
        return a.first < b.first;
    });
}

} // namespace

std::vector<Fragment> extract_region_fragments(
    const std::vector<ReadRecord>& reads,
    int32_t reg_start,
    int32_t reg_end,
    const std::string& ref_seq,
    const CallerConfig& cfg) {
    (void)ref_seq;
    // Slight margin outside [reg_start, reg_end) keeps anchor bases intact for PairHMM.
    const int32_t win_start = reg_start;
    const int32_t win_end = reg_end;
    const int32_t clip_lo = reg_start + 3;
    const int32_t clip_hi = reg_end - 3;

    std::vector<Fragment> frags;
    frags.reserve(reads.size());

    for (const ReadRecord& r : reads) {
        if (is_lowbq_burst_read(r, ref_seq, cfg)) continue;
        Fragment f;
        if (slice_read_to_window(r, win_start, win_end, clip_lo, clip_hi, f)) {
            f.qname_hash = fnv1a_hash(r.qname);
            frags.push_back(std::move(f));
        }
    }

    // Deterministic unbiased downsampling if coverage exceeds max_reads_per_region.
    if (static_cast<int>(frags.size()) > cfg.max_reads_per_region) {
        std::sort(frags.begin(), frags.end(), [](const Fragment& a, const Fragment& b) {
            if (a.ref_start != b.ref_start) return a.ref_start < b.ref_start;
            if (a.ref_end != b.ref_end) return a.ref_end < b.ref_end;
            if (a.has_rev != b.has_rev) return a.has_rev < b.has_rev;
            return a.seq < b.seq;
        });
        std::vector<Fragment> kept;
        kept.reserve(static_cast<size_t>(cfg.max_reads_per_region));
        const size_t n = frags.size();
        const size_t k = static_cast<size_t>(cfg.max_reads_per_region);
        for (size_t i = 0; i < k; ++i) {
            size_t idx = (i * n) / k;
            kept.push_back(std::move(frags[idx]));
        }
        frags = std::move(kept);
    }
    return frags;
}

VariantAllele normalize_allele(int32_t pos, std::string ref, std::string alt, const std::string& full_ref) {
    // 1. Trim matching suffix, left-shifting with reference base if either becomes length 1.
    while (!ref.empty() && !alt.empty() && ref.back() == alt.back()) {
        if (ref.size() == 1 || alt.size() == 1) {
            if (pos <= 0) break;
            --pos;
            char prev = full_ref[static_cast<size_t>(pos)];
            ref.pop_back();
            alt.pop_back();
            ref.insert(ref.begin(), prev);
            alt.insert(alt.begin(), prev);
        } else {
            ref.pop_back();
            alt.pop_back();
        }
    }
    // 2. Trim matching prefix down to at least 1 base.
    size_t pfx = 0;
    while (pfx + 1 < ref.size() && pfx + 1 < alt.size() && ref[pfx] == alt[pfx]) {
        ++pfx;
    }
    if (pfx > 0) {
        pos += static_cast<int32_t>(pfx);
        ref.erase(0, pfx);
        alt.erase(0, pfx);
    }
    return VariantAllele{pos, std::move(ref), std::move(alt)};
}

std::vector<VariantAllele> decompose_haplotype(
    const std::string& hap_seq,
    int32_t reg_start,
    int32_t reg_end,
    const std::string& full_ref) {
    const int n = reg_end - reg_start;
    const int m = static_cast<int>(hap_seq.size());
    if (n <= 0 || m <= 0) return {};
    if (m == n && full_ref.compare(static_cast<size_t>(reg_start), static_cast<size_t>(n), hap_seq) == 0) {
        return {};
    }

    // Fast common prefix / suffix trimming before Gotoh DP!
    int pfx = 0;
    while (pfx < n && pfx < m && full_ref[reg_start + pfx] == hap_seq[pfx]) ++pfx;
    int sfx = 0;
    while (sfx < n - pfx && sfx < m - pfx &&
           full_ref[reg_end - 1 - sfx] == hap_seq[m - 1 - sfx]) {
        ++sfx;
    }

    const int n2 = n - pfx - sfx;
    const int m2 = m - pfx - sfx;
    const int32_t ref_off = reg_start + pfx;

    // Fast path: pure single SNP (or substitution of length 1).
    if (n2 == 1 && m2 == 1) {
        VariantAllele va{ref_off, std::string(1, full_ref[ref_off]), std::string(1, hap_seq[pfx])};
        return {va};
    }
    // Fast path: pure insertion.
    if (n2 == 0 && m2 > 0) {
        int32_t apos = std::max<int32_t>(0, ref_off - 1);
        char anc = full_ref[apos];
        std::string alt = std::string(1, anc) + hap_seq.substr(static_cast<size_t>(pfx), static_cast<size_t>(m2));
        return {normalize_allele(apos, std::string(1, anc), std::move(alt), full_ref)};
    }
    // Fast path: pure deletion.
    if (m2 == 0 && n2 > 0) {
        int32_t apos = std::max<int32_t>(0, ref_off - 1);
        std::string ref = full_ref.substr(static_cast<size_t>(apos), static_cast<size_t>(n2 + 1));
        std::string alt(1, full_ref[apos]);
        return {normalize_allele(apos, std::move(ref), std::move(alt), full_ref)};
    }

    // General Gotoh affine-gap global alignment on trimmed core [ref_off..ref_off+n2) vs hap_seq[pfx..pfx+m2).
    // Include 1-base anchor if available for clean VCF left-aligned decomposition.
    static constexpr int MATCH = 2;
    static constexpr int MISM = -4;
    static constexpr int GAP_O = -6;
    static constexpr int GAP_E = -1;
    static constexpr int NEG_INF = -100000000;

    // DP dimensions (n2+1) x (m2+1). Cap guard for extreme pathological lengths.
    if (static_cast<int64_t>(n2 + 1) * (m2 + 1) > 4000000) {
        // Fallback: single block replacement anchored on left.
        int32_t apos = std::max<int32_t>(0, ref_off - 1);
        int extra = ref_off - apos;
        std::string r = full_ref.substr(static_cast<size_t>(apos), static_cast<size_t>(n2 + extra));
        std::string a = full_ref.substr(static_cast<size_t>(apos), static_cast<size_t>(extra)) +
                        hap_seq.substr(static_cast<size_t>(pfx), static_cast<size_t>(m2));
        return {normalize_allele(apos, std::move(r), std::move(a), full_ref)};
    }

    const int W = m2 + 1;
    const size_t SZ = static_cast<size_t>(n2 + 1) * static_cast<size_t>(W);
    std::vector<int> M(SZ, NEG_INF), I(SZ, NEG_INF), D(SZ, NEG_INF);
    // Traceback codes: 0=from M, 1=from I, 2=from D.
    std::vector<uint8_t> tbM(SZ, 0), tbI(SZ, 0), tbD(SZ, 0);

    M[0] = 0;
    for (int j = 1; j <= m2; ++j) {
        I[j] = GAP_O + (j - 1) * GAP_E;
        tbI[j] = (j == 1) ? 0 : 1;
    }
    for (int i = 1; i <= n2; ++i) {
        D[static_cast<size_t>(i) * W] = GAP_O + (i - 1) * GAP_E;
        tbD[static_cast<size_t>(i) * W] = (i == 1) ? 0 : 2;
    }

    for (int i = 1; i <= n2; ++i) {
        char rc = full_ref[ref_off + i - 1];
        size_t row = static_cast<size_t>(i) * W;
        size_t prow = static_cast<size_t>(i - 1) * W;
        for (int j = 1; j <= m2; ++j) {
            char hc = hap_seq[pfx + j - 1];
            int sc = (rc == hc) ? MATCH : MISM;

            // I: insertion in hap (gap in ref), advance j
            int i_open = M[row + j - 1] + GAP_O;
            int i_ext = I[row + j - 1] + GAP_E;
            if (i_ext >= i_open) { I[row + j] = i_ext; tbI[row + j] = 1; }
            else { I[row + j] = i_open; tbI[row + j] = 0; }

            // D: deletion in hap (gap in hap), advance i
            int d_open = M[prow + j] + GAP_O;
            int d_ext = D[prow + j] + GAP_E;
            if (d_ext >= d_open) { D[row + j] = d_ext; tbD[row + j] = 2; }
            else { D[row + j] = d_open; tbD[row + j] = 0; }

            // M: match/mismatch
            int mm = M[prow + j - 1];
            int mi = I[prow + j - 1];
            int md = D[prow + j - 1];
            // Tie-break favoring finishing gaps earlier (left-shift friendly).
            int best = mm;
            uint8_t bt = 0;
            if (mi > best) { best = mi; bt = 1; }
            if (md > best) { best = md; bt = 2; }
            M[row + j] = best + sc;
            tbM[row + j] = bt;
        }
    }

    // Backtrace from best ending state at (n2, m2).
    int i = n2, j = m2;
    size_t last = static_cast<size_t>(n2) * W + m2;
    uint8_t st = 0;
    int best_end = M[last];
    if (I[last] > best_end) { best_end = I[last]; st = 1; }
    if (D[last] > best_end) { best_end = D[last]; st = 2; }

    std::string ops;
    ops.reserve(static_cast<size_t>(n2 + m2));
    while (i > 0 || j > 0) {
        size_t idx = static_cast<size_t>(i) * W + j;
        if (st == 0) {
            uint8_t prev = tbM[idx];
            ops.push_back('M');
            --i;
            --j;
            st = prev;
        } else if (st == 1) {
            uint8_t prev = tbI[idx];
            ops.push_back('I');
            --j;
            st = prev;
        } else {
            uint8_t prev = tbD[idx];
            ops.push_back('D');
            --i;
            st = prev;
        }
    }
    std::reverse(ops.begin(), ops.end());

    // Emit canonical atomic variants from alignment ops.
    std::vector<VariantAllele> events;
    int ri = 0, hi = 0;
    size_t oi = 0;
    while (oi < ops.size()) {
        char op = ops[oi];
        if (op == 'M') {
            char rc = full_ref[ref_off + ri];
            char hc = hap_seq[pfx + hi];
            if (rc != hc) {
                events.push_back(VariantAllele{ref_off + ri, std::string(1, rc), std::string(1, hc)});
            }
            ++ri;
            ++hi;
            ++oi;
        } else if (op == 'I') {
            size_t oe = oi;
            while (oe < ops.size() && ops[oe] == 'I') ++oe;
            int len = static_cast<int>(oe - oi);
            int32_t apos = std::max<int32_t>(0, ref_off + ri - 1);
            char anc = full_ref[apos];
            std::string alt = std::string(1, anc) + hap_seq.substr(static_cast<size_t>(pfx + hi), static_cast<size_t>(len));
            events.push_back(normalize_allele(apos, std::string(1, anc), std::move(alt), full_ref));
            hi += len;
            oi = oe;
        } else { // 'D'
            size_t oe = oi;
            while (oe < ops.size() && ops[oe] == 'D') ++oe;
            int len = static_cast<int>(oe - oi);
            int32_t apos = std::max<int32_t>(0, ref_off + ri - 1);
            std::string r = full_ref.substr(static_cast<size_t>(apos), static_cast<size_t>(len + 1));
            std::string a(1, full_ref[apos]);
            events.push_back(normalize_allele(apos, std::move(r), std::move(a), full_ref));
            ri += len;
            oi = oe;
        }
    }

    // Sort and merge any overlapping normalized events (e.g. from adjacent indels) cleanly.
    std::sort(events.begin(), events.end());
    std::vector<VariantAllele> merged;
    for (const VariantAllele& ev : events) {
        if (!merged.empty()) {
            VariantAllele& prev = merged.back();
            int32_t prev_end = prev.pos + static_cast<int32_t>(prev.ref.size());
            int32_t ev_end = ev.pos + static_cast<int32_t>(ev.ref.size());
            // Only merge strictly overlapping events (same base position or overlapping span).
            // Separate adjacent SNPs cleanly; merge adjacent indel+indel or indel overlapping SNP.
            bool overlap = ev.pos < prev_end;
            bool both_indel_adj = (ev.pos == prev_end) && (prev.is_indel() || ev.is_indel());
            if (overlap || both_indel_adj) {
                int32_t new_pos = std::min(prev.pos, ev.pos);
                int32_t new_end = std::max(prev_end, ev_end);
                // Reconstruct haplotype sequence across [new_pos, new_end).
                std::string new_ref = full_ref.substr(static_cast<size_t>(new_pos), static_cast<size_t>(new_end - new_pos));
                std::string new_alt;
                // Apply prev then ev if disjoint, else re-skip carefully.
                if (ev.pos >= prev_end) {
                    new_alt = full_ref.substr(static_cast<size_t>(new_pos), static_cast<size_t>(prev.pos - new_pos)) +
                              prev.alt +
                              full_ref.substr(static_cast<size_t>(prev_end), static_cast<size_t>(ev.pos - prev_end)) +
                              ev.alt +
                              full_ref.substr(static_cast<size_t>(ev_end), static_cast<size_t>(new_end - ev_end));
                    prev = normalize_allele(new_pos, std::move(new_ref), std::move(new_alt), full_ref);
                    continue;
                } else if (prev.alt.size() == 1 && prev.ref.size() > 1 && ev.pos > prev.pos && ev.pos < prev_end) {
                    // Deletion overlaps a SNP inside deleted span: shouldn't happen from valid alignment, skip duplicate.
                    continue;
                } else {
                    // Anchor-shared overlap (e.g. SNP at anchor + indel, or two indels sharing anchor).
                    int32_t p_rel_off = prev.pos - new_pos;
                    int32_t e_rel_off = ev.pos - new_pos;
                    if (prev.ref.size() == 1 && prev.alt.size() > 1 && ev.pos == prev.pos) {
                        // Replace base in insertion anchor.
                        if (ev.is_snp()) {
                            prev.alt[0] = ev.alt[0];
                            continue;
                        }
                    }
                    (void)p_rel_off;
                    (void)e_rel_off;
                    // Fallback: keep both unless identical.
                    if (prev == ev) continue;
                }
            }
        }
        merged.push_back(ev);
    }
    // Remove no-op alleles.
    merged.erase(std::remove_if(merged.begin(), merged.end(),
        [](const VariantAllele& v) { return v.ref == v.alt; }), merged.end());
    return merged;
}

std::vector<Haplotype> assemble_haplotypes(
    const std::string& full_ref,
    int32_t reg_start,
    int32_t reg_end,
    const std::vector<ReadRecord>& region_reads,
    const CallerConfig& cfg) {
    const std::string ref_hap = full_ref.substr(static_cast<size_t>(reg_start), static_cast<size_t>(reg_end - reg_start));
    std::vector<Haplotype> haps;
    std::unordered_set<std::string> seen;

    // Always place reference haplotype at index 0.
    Haplotype h0;
    h0.seq = ref_hap;
    h0.is_ref = true;
    h0.dbg_support = 1000000;
    seen.insert(ref_hap);
    haps.push_back(std::move(h0));

    auto add_hap = [&](std::string seq, int sup) {
        if (seq.empty() || !has_only_acgt(seq)) return;
        if (!seen.insert(seq).second) return;
        Haplotype h;
        h.events = decompose_haplotype(seq, reg_start, reg_end, full_ref);
        if (h.events.empty()) return;
        h.seq = std::move(seq);
        h.is_ref = false;
        h.dbg_support = sup;
        haps.push_back(std::move(h));
    };

    // 1. Filter dark-cycle low-BQ burst reads once for both DBG and CIGAR/spanning assembly.
    std::vector<ReadRecord> clean_reads;
    clean_reads.reserve(region_reads.size());
    for (const ReadRecord& r : region_reads) {
        if (!is_lowbq_burst_read(r, full_ref, cfg)) clean_reads.push_back(r);
    }
    auto frags = extract_region_fragments(clean_reads, reg_start, reg_end, full_ref, cfg);

    // 2. Run multi-k De Bruijn graph assembly (try progressively larger k if reference has cycles).
    for (int k : cfg.kmer_sizes) {
        bool had_cycle = false;
        auto dbg_paths = run_dbg_for_k(ref_hap, frags, k, cfg, had_cycle);
        if (dbg_paths.size() > 32) dbg_paths.resize(32);
        for (auto& [seq, sup] : dbg_paths) {
            add_hap(std::move(seq), sup);
        }
        if (!had_cycle && dbg_paths.size() >= 2) {
            // Clean acyclic graph produced haplotypes; no need for much larger k.
            break;
        }
    }

    // 3. Extract CIGAR-derived candidate alleles & co-occurring allele combos.
    std::vector<std::pair<VariantAllele, CandEventStat>> cands;
    std::vector<std::pair<std::vector<VariantAllele>, int>> cooccur;
    extract_cigar_candidates(full_ref, reg_start, reg_end, clean_reads, cfg, cands, cooccur);

    int injected_singles = 0;
    for (const auto& [va, st] : cands) {
        if (injected_singles >= cfg.max_cigar_single_haps) break;
        std::string hseq;
        if (apply_events_to_ref_hap(full_ref, reg_start, reg_end, {va}, hseq)) {
            add_hap(std::move(hseq), st.count);
            ++injected_singles;
        }
    }

    // Hom-alt backbone injection using actual local site coverage (not total region fragment count),
    // so homozygous variants inside clusters never split apart across haplotypes.
    std::vector<VariantAllele> backbone;
    int max_bb_sup = 0;
    for (const auto& [va, st] : cands) {
        double local_frac = static_cast<double>(st.count) / std::max(1, st.local_cov);
        if (st.count >= 3 && local_frac >= 0.65) {
            bool overlaps = false;
            int32_t ve = va.pos + static_cast<int32_t>(va.ref.size());
            for (const auto& b : backbone) {
                int32_t be = b.pos + static_cast<int32_t>(b.ref.size());
                if (va.pos < be && b.pos < ve) { overlaps = true; break; }
            }
            if (!overlaps) {
                backbone.push_back(va);
                if (st.count > max_bb_sup) max_bb_sup = st.count;
            }
        }
    }
    if (backbone.size() >= 2) {
        std::sort(backbone.begin(), backbone.end());
        std::string hseq;
        if (apply_events_to_ref_hap(full_ref, reg_start, reg_end, backbone, hseq)) {
            add_hap(std::move(hseq), max_bb_sup);
        }
        // Inject backbone + each non-overlapping candidate allele (guarantees matched background for 1/1 + 0/1!).
        for (const auto& [va, st] : cands) {
            int32_t ve = va.pos + static_cast<int32_t>(va.ref.size());
            bool overlaps = false;
            for (const auto& b : backbone) {
                int32_t be = b.pos + static_cast<int32_t>(b.ref.size());
                if (va.pos < be && b.pos < ve) { overlaps = true; break; }
            }
            if (!overlaps) {
                std::vector<VariantAllele> combo = backbone;
                combo.push_back(va);
                std::sort(combo.begin(), combo.end());
                std::string cseq;
                if (apply_events_to_ref_hap(full_ref, reg_start, reg_end, combo, cseq)) {
                    add_hap(std::move(cseq), st.count);
                }
            }
        }
    }
    // Also inject backbone-minus-one when backbone has >= 2 events (so a site on the backbone
    // always has its matched ref counterpart against neighboring background variants!).
    if (backbone.size() >= 2 && backbone.size() <= 6) {
        for (size_t skip = 0; skip < backbone.size(); ++skip) {
            std::vector<VariantAllele> sub;
            for (size_t t = 0; t < backbone.size(); ++t) {
                if (t != skip) sub.push_back(backbone[t]);
            }
            std::string sseq;
            if (apply_events_to_ref_hap(full_ref, reg_start, reg_end, sub, sseq)) {
                add_hap(std::move(sseq), 2);
            }
        }
    }

    int injected_combos = 0;
    for (const auto& [combo, cnt] : cooccur) {
        if (injected_combos >= 16) break;
        std::string hseq;
        if (apply_events_to_ref_hap(full_ref, reg_start, reg_end, combo, hseq)) {
            add_hap(std::move(hseq), cnt);
            ++injected_combos;
        }
    }

    // 4. Spanning-read exact haplotype injection (great for repeat compound hets & HiFi/ONT).
    std::vector<std::pair<std::string, int>> span_haps;
    extract_spanning_read_haplotypes(reg_start, reg_end, clean_reads, cfg, span_haps);
    int injected_spans = 0;
    for (auto& [seq, cnt] : span_haps) {
        if (injected_spans >= 16) break;
        add_hap(std::move(seq), cnt);
        ++injected_spans;
    }

    // Sort non-ref haplotypes deterministically by (support desc, event count asc, seq asc).
    if (haps.size() > 2) {
        std::sort(haps.begin() + 1, haps.end(), [](const Haplotype& a, const Haplotype& b) {
            if (a.dbg_support != b.dbg_support) return a.dbg_support > b.dbg_support;
            if (a.events.size() != b.events.size()) return a.events.size() < b.events.size();
            return a.seq < b.seq;
        });
    }

    // Also preserve high-count single/backbone+single alleles so DBG cannot crowd them out.
    const size_t max_pre_haps = static_cast<size_t>(std::max(cfg.max_eval_haplotypes * 2, 64));
    if (haps.size() > max_pre_haps) {
        haps.resize(max_pre_haps);
    }
    return haps;
}

} // namespace haploloom
