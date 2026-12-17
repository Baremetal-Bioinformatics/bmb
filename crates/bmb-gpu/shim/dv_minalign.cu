// Split two-stage GPU minimizer aligner for `bmb run --caller deepvariant`.
//
// Operates directly on 2 MiB-aligned THP HostBuf memory (no cudaHostRegister,
// no large cudaMalloc). Matches Rung 3C exact algorithm:
// - Stage 1a (`dv_seed_unique_kernel`): pure-register fast path for ~85% unique
//   reads (zero LTAB stack allocation). Non-unique reads append to `slow_idx`.
// - Stage 1b (`dv_seed_repeat_kernel`): rarest-first (occ ascending) seeding
//   into a 256-slot O(1) open-addressed local table (zero eviction, TOPK=16).
// - Stage 2 (`dv_score_and_pair_kernel`): ungapped fast path + banded +/-16
//   BWA-MEM SW + paired-end pairing + insert-size-bounded 11-mer mate rescue with honest
//   runner-up rescue + BWA-MEM-inspired paired/diverged-repeat MAPQ calibration.
#include "bmb_gpu.h"
#include <cuda_runtime.h>
#include <math.h>
#include <new>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

namespace {

constexpr int DV_K = 21;
constexpr int DV_W = 11;
constexpr uint64_t DV_KMASK = (1ULL << (2 * DV_K)) - 1ULL;
constexpr int DV_TOPK = 16;
constexpr int DV_MAX_RLEN = 160;
constexpr int DV_MAX_MIN = 40;

__device__ static inline uint64_t dv_hash64(uint64_t key) {
    key = (~key + (key << 21)) & DV_KMASK;
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8)) & DV_KMASK;
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4)) & DV_KMASK;
    key = key ^ (key >> 28);
    key = (key + (key << 31)) & DV_KMASK;
    return key;
}

__device__ static inline uint64_t dv_mix64(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}


// Stage 1a: pure-register unique-read fast path (zero local-memory LTAB and
// zero m_kmer[40] spill — probes `ht` inline as each minimizer exits the W=11 window).
__global__ void dv_seed_unique_kernel(
    const uint8_t* __restrict__ reads2b, uint32_t n_reads, int rlen,
    const bmb_dv_slot* __restrict__ ht, uint64_t ht_mask, uint32_t max_occ,
    bmb_dv_locus* __restrict__ out_top, uint8_t* __restrict__ out_rep_frac,
    uint8_t* __restrict__ out_min_occ, uint32_t* __restrict__ slow_idx,
    uint32_t* __restrict__ slow_cnt
) {
    uint32_t rid = blockIdx.x * blockDim.x + threadIdx.x;
    if (rid >= n_reads) return;
    const uint8_t* seq = reads2b + (size_t)rid * rlen;

    uint64_t uk[4];
    int32_t  up[4];
    uint8_t  uc[4], um[4];
    uint16_t u_minq[4], u_maxq[4];
    int nu = 0, n_u = 0, n_valid = 0, n_rep = 0, n_min = 0;
    bool overflow_u = false;

    uint64_t fwd = 0, rev = 0;
    int valid = 0;
    uint64_t buf_h[DV_W], buf_k[DV_W];
    uint16_t buf_p[DV_W];
    uint8_t  buf_s[DV_W];
    int bpos = 0, bcnt = 0, midx = -1;
    uint64_t mh = UINT64_MAX;
    uint16_t last_p = 0xFFFF;

    for (int i = 0; i < rlen; ++i) {
        uint8_t b = __ldg(seq + i);
        if (b >= 4) {
            valid = 0; bcnt = 0; midx = -1; mh = UINT64_MAX;
            continue;
        }
        fwd = ((fwd << 2) | b) & DV_KMASK;
        rev = (rev >> 2) | (uint64_t(3 - b) << (2 * (DV_K - 1)));
        if (++valid < DV_K) continue;
        if (fwd == rev) continue;
        uint8_t st = (fwd < rev) ? 0 : 1;
        uint64_t can = st ? rev : fwd;
        uint64_t h = dv_hash64(can);
        uint16_t qpos = (uint16_t)(i + 1 - DV_K);
        buf_h[bpos] = h; buf_k[bpos] = can; buf_p[bpos] = qpos; buf_s[bpos] = st;
        if (bcnt < DV_W) bcnt++;
        if (bcnt == DV_W) {
            if (midx == bpos || midx < 0) {
                mh = UINT64_MAX;
                #pragma unroll
                for (int j = 0; j < DV_W; ++j) {
                    if (buf_h[j] < mh) { mh = buf_h[j]; midx = j; }
                }
            } else if (h < mh) {
                mh = h; midx = bpos;
            }
            if (buf_p[midx] != last_p && n_min < DV_MAX_MIN) {
                uint64_t k = buf_k[midx];
                uint16_t mq = buf_p[midx];
                uint8_t  ms = buf_s[midx];
                last_p = mq;
                n_min++;

                uint64_t target = k + 1ULL;
                uint64_t slot_idx = dv_mix64(k) & ht_mask;
                uint64_t ko = 0, val = 0;
                for (int probe = 0; probe < 1024; ++probe) {
                    const bmb_dv_slot* sp = ht + ((slot_idx + probe) & ht_mask);
                    uint64_t sko = __ldg(&sp->key_occ);
                    uint64_t sk = sko >> 22;
                    if (sk == 0) break;
                    if (sk == target) { ko = sko; val = __ldg(&sp->val); break; }
                }
                uint32_t occ = (uint32_t)(ko & 0x3FFFFFULL);
                if (occ > max_occ) {
                    n_rep++;
                } else if (occ > 0) {
                    n_valid++;
                    if (occ == 1) {
                        n_u++;
                        uint32_t tid = (uint32_t)(val >> 33);
                        int32_t rpos = (int32_t)((val >> 1) & 0xFFFFFFFFULL);
                        uint32_t rst = (uint32_t)(val & 1ULL), is_rev = (rst ^ ms);
                        int32_t diag = is_rev ? (rpos - (rlen - DV_K - (int32_t)mq)) : (rpos - (int32_t)mq);
                        if (diag < 0) diag = 0;
                        uint64_t bk = (uint64_t(tid) << 25) | (uint64_t(is_rev) << 24) | (uint64_t(diag >> 7) & 0xFFFFFFULL);
                        int f = -1;
                        for (int u = 0; u < nu; ++u) {
                            if (uk[u] == bk) { f = u; break; }
                        }
                        if (f >= 0) {
                            if (uc[f] < 250) uc[f]++;
                            if (mq < u_minq[f]) u_minq[f] = mq;
                            if (mq > u_maxq[f]) u_maxq[f] = mq;
                            if (diag == up[f]) { if (um[f] < 250) um[f]++; }
                            else if (um[f] <= 1) { up[f] = diag; um[f] = 1; }
                            else um[f]--;
                        } else if (nu < 4) {
                            uk[nu] = bk; up[nu] = diag; uc[nu] = 1; um[nu] = 1;
                            u_minq[nu] = mq; u_maxq[nu] = mq;
                            nu++;
                        } else {
                            overflow_u = true;
                        }
                    }
                }
            }
        }
        bpos = (bpos + 1 == DV_W) ? 0 : bpos + 1;
    }

    if (!overflow_u && n_rep == 0 && n_u >= 4 && nu > 0 && n_valid - n_u <= 1) {
        int best_i = 0, sec_c = 0;
        for (int i = 1; i < nu; ++i) {
            if (uc[i] > uc[best_i]) { sec_c = uc[best_i]; best_i = i; }
            else if (uc[i] > sec_c) sec_c = uc[i];
        }
        int qspan = (int)u_maxq[best_i] - (int)u_minq[best_i];
        if (uc[best_i] >= 4 && sec_c <= 1 && qspan >= 35) {
            bmb_dv_locus top[DV_TOPK];
            for (int t = 0; t < DV_TOPK; ++t) top[t] = {0xFFFFFFFFU, 0, 0, 0, 0};
            for (int i = 0; i < nu; ++i) {
                bmb_dv_locus cand{(uint32_t)(uk[i] >> 25), up[i], uc[i], (uint16_t)((uk[i] >> 24) & 1ULL), (uint32_t)uc[i]};
                int p = DV_TOPK - 1;
                if (cand.score <= top[p].score) continue;
                while (p > 0 && cand.score > top[p - 1].score) { top[p] = top[p - 1]; p--; }
                top[p] = cand;
            }
            for (int t = 0; t < DV_TOPK; ++t) out_top[(size_t)rid * DV_TOPK + t] = top[t];
            out_rep_frac[rid] = 0;
            out_min_occ[rid] = 1;
            return;
        }
    }

    // Queue non-unique / multi-hit / low-seed read for Stage 1b (LTAB=256).
    uint32_t pos = atomicAdd(slow_cnt, 1U);
    slow_idx[pos] = rid;
}

// Stage 1b: Warp-cooperative (1 warp = 1 repeat read) rarest-first 256-slot
// open-addressed table living 100% in on-chip __shared__ SRAM (zero local-memory
// spills, 32-way parallel `ht` probing, 32-wide coalesced `postings` expansion,
// per-candidate unique seed counts in `top[t].pad`, overflow bit in `rep_frac`).
__device__ static inline uint8_t oriented_base(const uint8_t* __restrict__ raw, int rlen, int i, uint8_t is_rev) {
    if (!is_rev) return __ldg(raw + i);
    uint8_t b = __ldg(raw + (rlen - 1 - i));
    return (b < 4) ? (uint8_t)(3 - b) : 4;
}

#include "dv_k51.h"

template<bool K51>
__device__ __forceinline__ void dv_seed_cooperative(
    const uint8_t* __restrict__ reads2b, int rlen,
    const bmb_dv_slot* __restrict__ ht, uint64_t ht_mask,
    const uint64_t* __restrict__ postings, uint32_t max_occ,
    const uint32_t* __restrict__ slow_idx, const uint32_t* __restrict__ slow_cnt,
    bmb_dv_locus* __restrict__ out_top, uint8_t* __restrict__ out_rep_frac,
    uint8_t* __restrict__ out_min_occ,
    uint32_t* k51_idx, uint32_t* k51_cnt
) {
    constexpr int WARPS_PER_BLK = 2; // Two independent reads per block.
    constexpr int LTAB = 256;

    __shared__ uint64_t seed_keys[WARPS_PER_BLK][K51 ? 1 : 160];
    __shared__ SeedTable tables[WARPS_PER_BLK];
    __shared__ uint64_t s_kmer[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint64_t s_val[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint32_t s_occ[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint16_t s_qpos[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint8_t  s_strand[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint8_t  s_ord[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ int      s_meta[WARPS_PER_BLK];

    const int w = threadIdx.x >> 5;
    const int lane = threadIdx.x & 31;
    SeedTable& table = tables[w];
    const uint32_t warp_global = (uint32_t)(blockIdx.x * WARPS_PER_BLK + w);
    const uint32_t total_warps = (uint32_t)(gridDim.x * WARPS_PER_BLK);
    const uint32_t n_slow = *slow_cnt;

    for (uint32_t si = warp_global; si < n_slow; si += total_warps) {
        uint32_t rid = slow_idx[si];
        const uint8_t* seq = reads2b + (size_t)rid * rlen;

        // Reuse LTAB storage before the first insertion.
        int extracted = extract_cooperative<K51>(seq, rlen, lane, table.keys, seed_keys[w],
            table.first_seed, table.positions, s_kmer[w], s_qpos[w], s_strand[w]);
        __syncwarp();
        // Clear shared LTAB in parallel across all 32 lanes
        for (int i = lane; i < LTAB; i += 32) {
            table.keys[i] = UINT64_MAX;
        }
        if (lane == 0) {
            s_meta[w] = extracted;
            table.used = 0U;
            table.strong = 0U;
            table.overflow = 0U;
        }
        __syncwarp();

        int n_min = s_meta[w];
        // 32-way parallel hash-table probing across all minimizers of this read
        for (int m = lane; m < n_min; m += 32) {
            uint64_t k = s_kmer[w][m], target = K51 ? ((k >> 22) ? (k >> 22) : 1) : k + 1;
            uint64_t slot_idx = dv_mix64(k) & ht_mask;
            uint64_t ko = 0, val = 0;
            for (int probe = 0; probe < 1024; ++probe) {
                const bmb_dv_slot* sp = ht + ((slot_idx + probe) & ht_mask);
                uint64_t sko = __ldg(&sp->key_occ);
                uint64_t sk = sko >> 22;
                if (sk == 0) break;
                if (sk == target) { ko = sko; val = __ldg(&sp->val); break; }
            }
            s_occ[w][m] = (uint32_t)(ko & 0x3FFFFFULL);
            s_val[w][m] = val;
        }
        __syncwarp();

        // Stable rank by (occurrence count, original index). All lanes
        // participate in the ballots, including the partial second tile.
        int n_valid = 0, n_rep = 0, n_single = 0;
        for (int first = 0; first < n_min; first += 32) {
            int m = first + lane;
            uint32_t occ = m < n_min ? s_occ[w][m] : 0;
            bool valid = occ && occ <= max_occ;
            n_valid += seed_popcount(seed_ballot(valid));
            n_rep += seed_popcount(seed_ballot(occ > max_occ));
            n_single += seed_popcount(seed_ballot(valid && occ == 1));
            if (valid) {
                int rank = 0;
                #pragma unroll 4
                for (int j = 0; j < n_min; ++j) {
                    uint32_t other = s_occ[w][j];
                    rank += other && (other < occ || (other == occ && j < m));
                }
                s_ord[w][rank] = uint8_t(m);
            }
        }
        __syncwarp();
        uint64_t rhash = dv_mix64((n_min > 0 ? s_kmer[w][0] : 0ULL) ^ ((uint64_t)rid * 0x9E3779B97F4A7C15ULL));

        for (int oi = 0; oi < n_valid; ++oi) {
            int m = s_ord[w][oi];
            uint32_t occ = s_occ[w][m];
            if (oi >= 16 && table.strong && occ > 256U) break;
            // Singleton postings are inline. One lane per minimizer prepares a
            // contiguous batch while preserving the original seed order.
            int singles = occ == 1 ? min(32, n_single - oi) : 0;
            if (lane < singles) m = s_ord[w][oi + lane];
            uint64_t val = s_val[w][m];
            uint32_t qpos = s_qpos[w][m], qst = s_strand[w][m];
            uint32_t j_off = (occ > 32U) ? (uint32_t)((rhash ^ ((uint64_t)oi * 0xBF58476D1CE4E5B9ULL)) % occ) : 0U;

            for (uint32_t base = 0; base < (singles ? uint32_t(singles) : occ); base += 32U) {
                uint32_t j = base + (uint32_t)lane;
                bool active = singles ? lane < singles : j < occ;
                uint64_t bk = 0;
                int diag = 0;
                if (active) {
                    uint32_t idx = j + j_off;
                    if (idx >= occ) idx -= occ;
                    uint64_t hit = (occ == 1U) ? val : __ldg(postings + val + idx);
                    uint32_t tid = (uint32_t)(hit >> 33);
                    int32_t rpos = (int32_t)((hit >> 1) & 0xFFFFFFFFULL);
                    uint32_t rst = (uint32_t)(hit & 1ULL), is_rev = (rst ^ qst);
                    diag = is_rev ? (rpos - (rlen - (K51 ? DV_K2 : DV_K) - (int32_t)qpos)) : (rpos - (int32_t)qpos);
                    if (diag < 0) diag = 0;
                    bk = (uint64_t(tid) << 25) | (uint64_t(is_rev) << 24) | (uint64_t(diag >> 7) & 0xFFFFFFULL);
                }
                admit_seed_wave(table, lane, active, bk, diag, oi, singles != 0);
            }
            if (singles) oi += singles - 1;
        }

        if (lane == 0) {
            auto locus_hash = [rhash](const bmb_dv_locus& a) -> uint64_t {
                uint64_t x = ((uint64_t)a.tid << 33) | ((uint64_t)(uint32_t)a.pos << 1) | (uint64_t)a.strand;
                return dv_mix64(x ^ rhash);
            };
            auto locus_better = [&](const bmb_dv_locus& a, const bmb_dv_locus& b) -> bool {
                if (a.score != b.score) return a.score > b.score;
                if (a.pad != b.pad) return a.pad > b.pad;
                uint64_t ha = locus_hash(a), hb = locus_hash(b);
                if (ha != hb) return ha < hb;
                if (a.tid != b.tid) return a.tid < b.tid;
                if (a.pos != b.pos) return a.pos < b.pos;
                return a.strand < b.strand;
            };
            bmb_dv_locus top[DV_TOPK];
            for (int t = 0; t < DV_TOPK; ++t) {
                top[t] = {0xFFFFFFFFU, 0, 0, 0, 0};
            }
            for (uint32_t used = 0; used < table.used; ++used) {
                int sl = table.occupied[used];
                uint64_t bk = table.keys[sl];
                uint16_t c = (uint16_t)min(250u, uint32_t(table.counts[sl]));
                uint32_t cu = table.unique_counts[sl];
                bmb_dv_locus cand{(uint32_t)(bk >> 25), table.positions[sl], c, (uint16_t)((bk >> 24) & 1ULL), cu};
                // Only the occupied prefix needs to move. Real candidates
                // always outrank the zero-score sentinels.
                if (used >= DV_TOPK && !locus_better(cand, top[DV_TOPK - 1])) continue;
                int p = min(int(used), DV_TOPK - 1);
                while (p > 0 && locus_better(cand, top[p - 1])) {
                    top[p] = top[p - 1];
                    p--;
                }
                top[p] = cand;
            }
            uint8_t rarest = n_valid ? uint8_t(min(255u, s_occ[w][s_ord[w][0]])) : 255;
            if (finish_repeat_seeds<K51>(top, out_top + uint64_t(rid) * DV_TOPK,
                    out_rep_frac + rid, out_min_occ + rid, n_min, n_valid, n_rep,
                    rarest, table.overflow != 0)) {
                k51_idx[atomicAdd(k51_cnt, 1u)] = rid;
            }
        }
        __syncwarp();
    }
}

__global__ void dv_seed_repeat_kernel(
    const uint8_t* __restrict__ reads2b, int rlen,
    const bmb_dv_slot* __restrict__ ht, uint64_t ht_mask,
    const uint64_t* __restrict__ postings, uint32_t max_occ,
    const uint32_t* __restrict__ slow_idx, const uint32_t* __restrict__ slow_cnt,
    bmb_dv_locus* __restrict__ out_top, uint8_t* __restrict__ out_rep_frac,
    uint8_t* __restrict__ out_min_occ,
    uint32_t* k51_idx, uint32_t* k51_cnt
) {
    dv_seed_cooperative<false>(reads2b, rlen, ht, ht_mask, postings, max_occ,
        slow_idx, slow_cnt, out_top, out_rep_frac, out_min_occ, k51_idx, k51_cnt);
}

__global__ void dv_seed_k51_kernel(
    const uint8_t* __restrict__ reads2b, int rlen,
    const bmb_dv_slot* __restrict__ ht, uint64_t ht_mask,
    const uint64_t* __restrict__ postings, uint32_t max_occ,
    const uint32_t* __restrict__ slow_idx, const uint32_t* __restrict__ slow_cnt,
    bmb_dv_locus* __restrict__ out_top, uint8_t* __restrict__ out_rep_frac,
    uint8_t* __restrict__ out_min_occ
) {
    dv_seed_cooperative<true>(reads2b, rlen, ht, ht_mask, postings, max_occ,
        slow_idx, slow_cnt, out_top, out_rep_frac, out_min_occ, nullptr, nullptr);
}

__device__ static inline int ungapped_score(
    const uint8_t* raw, int rlen, uint8_t is_rev,
    const uint8_t* ref, int clen, int pos
) {
    if (pos < 0 || pos > clen - rlen) return -1;
    int score = rlen, mismatches = 0;
    for (int i = 0; i < rlen; ++i) {
        uint8_t qb = oriented_base(raw, rlen, i, is_rev), rb = ref[pos + i];
        if (qb >= 4 || rb >= 4 || qb != rb) {
            if (++mismatches > 2 || i < 2 || i >= rlen - 2) return -1;
            score -= qb >= 4 || rb >= 4 ? 2 : 5;
        }
    }
    return score;
}

__device__ static inline int pair_span(int fwd, int rev, int rlen, int low, int high) {
    int64_t span = (int64_t)rev - fwd + rlen;
    return span >= low && span <= high ? (int)span : -1;
}

__device__ static inline int pair_score(int sum, int span, const short* isz_pen) {
    return max(0, sum - (int)isz_pen[min(span, 4095)]);
}

__device__ static void mate_rescue_gpu(
    const uint8_t* __restrict__ raw_mate, int rlen, uint8_t is_rev,
    const uint8_t* __restrict__ ref_contig, int32_t clen,
    const RescueSeeds& seeds, int lane,
    int anchor_pos, int anchor_sc, int pestat_low, int pestat_high, const short* isz_pen,
    int32_t& out_pos, int& out_sc, uint8_t& out_ungapped, int& out_sec_sc
) {
    out_sc = 0; out_pos = 0; out_ungapped = 0; out_sec_sc = 0;
    int64_t pos = anchor_pos;
    int64_t w0 = is_rev ? pos + pestat_low - rlen - 32 : pos + rlen - pestat_high - 32;
    int64_t w1 = is_rev ? pos + pestat_high + 32 : pos + rlen - pestat_low + 32;
    int win_start = (int)min((int64_t)clen, max((int64_t)0, w0));
    int win_end = (int)min((int64_t)clen, max((int64_t)0, w1));
    // Only the 11-mer search is windowed; SW scores against the full contig.
    if (win_end - win_start < 11) return;
    int nk = seeds.count;
    if (nk == 0) return;
    uint64_t low = seeds.low, high = seeds.high, middle = seeds.middle;
    int32_t cand_pos[8]; int cand_hits[8] = {0, 0, 0, 0, 0, 0, 0, 0}; int nc = 0;
    for (int base = win_start; base <= win_end - 11;) {
        uint32_t matches = 0;
        if (lane <= win_end - 11 - base) {
            int p = base + lane;
            uint32_t rk = 0;
            bool valid = true;
            #pragma unroll
            for (int j = 0; j < 11; ++j) {
                uint8_t b = ref_contig[p + j];
                valid &= b < 4;
                rk = (rk << 2) | b;
            }
            if (valid && (((rk & 64 ? high : low) >> (rk & 63)) & 1)
                && ((middle >> ((rk >> 7) & 63)) & 1)) {
                for (int t = 0; t < nk; ++t) if (rk == seeds.keys[t]) matches |= 1u << t;
            }
        }
        uint32_t lanes = seed_ballot(matches != 0);
        while (lanes) {
            int src = dv_first(lanes), rpos = base + src;
            lanes &= lanes - 1;
            uint32_t hits = uint32_t(dv_lane_get(int(matches), src));
            while (hits) {
                int t = dv_first(hits);
                hits &= hits - 1;
                int32_t est = max(0, rpos - seeds.offsets[t]);
                if (pair_span(is_rev ? anchor_pos : est, is_rev ? est : anchor_pos,
                              rlen, pestat_low, pestat_high) < 0) continue;
                int found = -1;
                for (int c = 0; c < nc; ++c) if (abs(cand_pos[c] - est) <= 16) { found = c; break; }
                if (found >= 0) cand_hits[found]++;
                else if (nc < 8) { cand_pos[nc] = est; cand_hits[nc] = 1; nc++; }
                else {
                    int m = 0;
                    for (int c = 1; c < 8; ++c) if (cand_hits[c] < cand_hits[m]) m = c;
                    if (cand_hits[m] <= 1) { cand_pos[m] = est; cand_hits[m] = 1; }
                }
            }
        }
        if (win_end - 11 - base < 32) break;
        base += 32;
    }
    int csc[8]; uint8_t cug[8];
    int best_c = -1, sec_c = -1;
    for (int c = 0; c < nc; ++c) {
        uint8_t ug = 0;
        int sc = dv_wave_narrow(raw_mate, rlen, is_rev, ref_contig, clen, cand_pos[c], ug, lane);
        csc[c] = sc; cug[c] = ug;
        if (best_c < 0 || sc > csc[best_c]) { sec_c = best_c; best_c = c; }
        else if (sec_c < 0 || sc > csc[sec_c]) { sec_c = c; }
    }
    // Wide-band (+/-56) fallback only on top-2 rescue candidates that look clipped/gapped.
    int top2[2] = {best_c, sec_c};
    for (int t = 0; t < 2; ++t) {
        int c = top2[t];
        if (c >= 0 && csc[c] >= 40 && csc[c] < rlen - 20) {
            int wsc = dv_wave_score<56>(raw_mate, rlen, is_rev, ref_contig, clen, cand_pos[c], lane);
            if (wsc > csc[c]) { csc[c] = wsc; cug[c] = 0; }
        }
    }
    best_c = -1;
    int ps[8];
    for (int c = 0; c < nc; ++c) {
        ps[c] = 0;
        int span = pair_span(is_rev ? anchor_pos : cand_pos[c], is_rev ? cand_pos[c] : anchor_pos,
                             rlen, pestat_low, pestat_high);
        if (span < 0) continue;
        ps[c] = pair_score(anchor_sc + csc[c], span, isz_pen);
        if (csc[c] >= 40 && (best_c < 0 || ps[c] > ps[best_c])) best_c = c;
    }
    if (best_c >= 0) {
        out_sc = csc[best_c]; out_pos = cand_pos[best_c]; out_ungapped = cug[best_c];
        for (int c = 0; c < nc; ++c) {
            if (csc[c] >= 40 && abs(cand_pos[c] - out_pos) > 50) out_sec_sc = max(out_sec_sc, ps[c]);
        }
    }
}

__device__ static inline uint8_t effective_rep_frac(
    uint8_t raw_rep_byte, const bmb_dv_locus* c, int n, int win_idx,
    uint32_t& out_uwin, bool& out_trunc
) {
    uint8_t raw_rep = raw_rep_byte & 0x7FU;
    bool ovf = (raw_rep_byte & 0x80U) != 0U;
    out_trunc = ovf;
    out_uwin = 0U;
    if (win_idx < 0 || win_idx >= n) return raw_rep;
    uint32_t u_win = c[win_idx].pad;
    out_uwin = u_win;
    uint32_t u_sec = 0U;
    for (int i = 0; i < n; ++i) {
        if (i == win_idx) continue;
        if (c[i].tid != c[win_idx].tid || c[i].strand != c[win_idx].strand || abs(c[i].pos - c[win_idx].pos) > 50) {
            if (c[i].pad > u_sec) u_sec = c[i].pad;
        }
    }
    if (u_win >= 3U && u_sec <= 1U) { out_trunc = false; return 0; }
    if (u_win >= 2U && u_win >= u_sec + 2U) { out_trunc = false; return (uint8_t)(raw_rep / 3U); }
    return raw_rep;
}

__device__ static inline uint8_t calc_se_mapq(
    int s1, int s2, int n_sub, uint8_t rep_frac, uint8_t min_occ, int rlen,
    uint32_t u_win, bool truncated
) {
    if (s1 < 30) return 0;
    int sub = max(s2, 19);
    if (sub >= s1) return 0;
    if (min_occ > DV_TOPK && rep_frac >= 50 && s2 == 0) return 0;
    float id_bwa = fmaxf(0.0f, 1.0f - (float)(rlen - s1) / (5.0f * (float)rlen));
    float id_len = fmaxf(0.0f, (float)s1 / (float)rlen);
    float ident  = fminf(id_bwa, id_len);
    float coef   = (rlen > 50) ? (3.912023f / logf((float)rlen)) : 1.0f; // log(50) / log(rlen)
    float tmp    = coef * ident * ident;
    float q      = 6.02f * (float)(s1 - sub) * tmp * tmp;
    if (n_sub > 0) q -= 4.343f * logf((float)(n_sub + 1));
    if (q < 0.0f) q = 0.0f;
    if (q > 60.0f) q = 60.0f;
    float eff_rep = (float)rep_frac;
    if (min_occ <= DV_TOPK && n_sub == 0) {
        if (s2 >= 30) {
            if (s1 - s2 >= 15) eff_rep *= 0.25f;
            else if (s1 - s2 >= 12) eff_rep *= 0.50f;
        } else if (s1 >= rlen - 30 && s1 - 19 >= 25) {
            eff_rep *= 0.25f;
        }
    }
    q *= (1.0f - eff_rep / 100.0f);
    (void)u_win; (void)truncated;
    return (uint8_t)(q + 0.499f);
}

__device__ static inline void calc_pe_mapq(
    int best_p_sc, int p_sub, int sub_p_sc, int n_p_sub,
    int sc1, int s1_sub, int n1_sub, uint8_t rep1, uint8_t mocc1, uint32_t u1, bool tr1,
    int sc2, int s2_sub, int n2_sub, uint8_t rep2, uint8_t mocc2, uint32_t u2, bool tr2,
    int rlen, uint8_t& out_mq1, uint8_t& out_mq2
) {
    int qp = (int)(6.02f * (float)max(0, best_p_sc - p_sub) + 0.499f);
    if (n_p_sub > 0) qp -= (int)(4.343f * logf((float)(n_p_sub + 1)) + 0.499f);
    qp = min(60, max(0, qp));

    uint8_t q1_se = calc_se_mapq(sc1, s1_sub, n1_sub, rep1, mocc1, rlen, u1, tr1);
    uint8_t q2_se = calc_se_mapq(sc2, s2_sub, n2_sub, rep2, mocc2, rlen, u2, tr2);

    float er1 = (float)rep1, er2 = (float)rep2;
    if (mocc1 <= DV_TOPK && n1_sub == 0) {
        if (s1_sub >= 30) {
            if (sc1 - s1_sub >= 15) er1 *= 0.25f;
            else if (sc1 - s1_sub >= 12) er1 *= 0.50f;
        } else if (sc1 >= rlen - 30 && sc1 - 19 >= 25) {
            er1 *= 0.25f;
        }
    }
    if (mocc2 <= DV_TOPK && n2_sub == 0) {
        if (s2_sub >= 30) {
            if (sc2 - s2_sub >= 15) er2 *= 0.25f;
            else if (sc2 - s2_sub >= 12) er2 *= 0.50f;
        } else if (sc2 >= rlen - 30 && sc2 - 19 >= 25) {
            er2 *= 0.25f;
        }
    }
    float er1_pre = er1, er2_pre = er2;
    if (q1_se >= 30 && er1_pre <= 15.0f) er2 *= 0.35f;
    if (q2_se >= 30 && er2_pre <= 15.0f) er1 *= 0.35f;
    if (sub_p_sc >= 60 && best_p_sc - sub_p_sc >= 20 && n_p_sub == 0
        && (mocc1 <= DV_TOPK || mocc2 <= DV_TOPK)) {
        er1 *= 0.35f;
        er2 *= 0.35f;
    }
    float p_scale = 1.0f - 0.5f * (er1 + er2) / 100.0f;
    int q_pair = (int)(qp * p_scale + 0.499f);
    bool blind_double_rep = (q1_se == 0 && q2_se == 0)
        && ((mocc1 > DV_TOPK && mocc2 > DV_TOPK)
            || (rep1 >= 50 && rep2 >= 50 && sub_p_sc == 0));
    if (blind_double_rep) q_pair = 0;

    out_mq1 = (uint8_t)min(60, max((int)q1_se, min(q_pair, (int)q1_se + 40)));
    out_mq2 = (uint8_t)min(60, max((int)q2_se, min(q_pair, (int)q2_se + 40)));
}

__device__ static inline uint64_t pair_tie_hash(uint32_t pid, uint32_t tid, int32_t pos1, int32_t pos2) {
    uint64_t x = ((uint64_t)pid * 0x9E3779B97F4A7C15ULL)
               ^ ((uint64_t)tid << 40)
               ^ ((uint64_t)(uint32_t)pos1 << 17)
               ^ (uint64_t)(uint32_t)pos2;
    return dv_mix64(x);
}

struct RescueBestState {
    uint32_t win_tid;
    int win_pos1, win_pos2;
    int win_sc1, win_sc2;
    uint8_t win_st1, win_st2, win_ug1, win_ug2;
    int win_i1, win_i2;
    bool tied1, tied2;
    int best_p_sc, sub_p_sc, n_p_sub, best_tlen;
    uint64_t best_hash;
};

__device__ static inline void consider_rescued_pair(
    RescueBestState& st, int rlen,
    uint32_t tid,
    int p1, int s1, uint8_t st1, uint8_t u1, int i1,
    int p2, int s2, uint8_t st2, uint8_t u2, int i2,
    int second_pair_sc, unsigned pid, int pestat_low, int pestat_high, const short* isz_pen
) {
    int fp = st1 ? p2 : p1, rrp = st1 ? p1 : p2;
    int isz = pair_span(fp, rrp, rlen, pestat_low, pestat_high);
    if (isz < 0) return;
    int ps = pair_score(s1 + s2, isz, isz_pen);
    bool distinct = (st.win_tid == 0xFFFFFFFFu)
        || (tid != st.win_tid || st1 != st.win_st1 || st2 != st.win_st2
            || abs(p1 - st.win_pos1) > 50 || abs(p2 - st.win_pos2) > 50);
    uint64_t hash = pair_tie_hash(pid, tid, p1, p2);
    if (ps > st.best_p_sc) {
        st.tied1 = st.tied2 = false;
    } else if (ps == st.best_p_sc && distinct) {
        st.tied1 |= tid != st.win_tid || st1 != st.win_st1 || abs(p1 - st.win_pos1) > 50;
        st.tied2 |= tid != st.win_tid || st2 != st.win_st2 || abs(p2 - st.win_pos2) > 50;
    }
    if (ps > st.best_p_sc || (ps == st.best_p_sc && distinct && hash < st.best_hash)) {
        if (distinct && st.best_p_sc >= 0) {
            st.sub_p_sc = max(st.sub_p_sc, st.best_p_sc);
            if (st.best_p_sc >= ps - 15) ++st.n_p_sub;
        }
        st.best_p_sc = ps; st.best_tlen = isz; st.best_hash = hash;
        st.win_tid = tid;
        st.win_pos1 = p1; st.win_sc1 = s1; st.win_st1 = st1; st.win_ug1 = u1; st.win_i1 = i1;
        st.win_pos2 = p2; st.win_sc2 = s2; st.win_st2 = st2; st.win_ug2 = u2; st.win_i2 = i2;
    } else if (distinct) {
        if (ps > st.sub_p_sc) st.sub_p_sc = ps;
        if (ps >= st.best_p_sc - 15) st.n_p_sub++;
    }
    st.sub_p_sc = max(st.sub_p_sc, second_pair_sc);
}

// Emit single-locus ungapped pairs. The k51 queue is free after both mates finish seeding.
__global__ void dv_pair_unique_kernel(
    const uint8_t* __restrict__ r1_2b, const uint8_t* __restrict__ r2_2b,
    const bmb_dv_locus* __restrict__ top1, const bmb_dv_locus* __restrict__ top2,
    const uint8_t* __restrict__ rep1, const uint8_t* __restrict__ rep2,
    const uint8_t* __restrict__ mocc1, const uint8_t* __restrict__ mocc2,
    uint32_t n_pairs, int rlen, const uint8_t* __restrict__ ref_flat,
    const uint64_t* __restrict__ contig_offs, const uint32_t* __restrict__ contig_lens,
    uint32_t* __restrict__ mid_idx, uint32_t* __restrict__ mid_cnt,
    bmb_dv_pair_out* __restrict__ out, int pestat_low, int pestat_high,
    const int16_t* __restrict__ isz_pen
) {
    uint32_t pid = blockIdx.x * blockDim.x + threadIdx.x;
    if (pid >= n_pairs) return;
    const uint8_t* raw1 = r1_2b + (size_t)pid * rlen;
    const uint8_t* raw2 = r2_2b + (size_t)pid * rlen;
    const bmb_dv_locus* c1 = top1 + (size_t)pid * DV_TOPK;
    const bmb_dv_locus* c2 = top2 + (size_t)pid * DV_TOPK;

    if (c1[0].tid != 0xFFFFFFFFu && c1[0].tid == c2[0].tid && c1[0].strand != c2[0].strand
        && c1[1].tid == 0xFFFFFFFFu && c2[1].tid == 0xFFFFFFFFu) {
        int span = pair_span(c1[0].strand ? c2[0].pos : c1[0].pos,
                             c1[0].strand ? c1[0].pos : c2[0].pos, rlen, pestat_low, pestat_high);
        if (span >= 0) {
            const uint8_t* ref = ref_flat + contig_offs[c1[0].tid];
            int clen = (int)contig_lens[c1[0].tid];
            int sc1 = ungapped_score(raw1, rlen, c1[0].strand, ref, clen, c1[0].pos);
            int sc2 = ungapped_score(raw2, rlen, c2[0].strand, ref, clen, c2[0].pos);
            int ps = pair_score(sc1 + sc2, span, isz_pen);
            int unpaired = sc1 + sc2 - 17;
            if (sc1 >= max(30, rlen - 22) && sc2 >= max(30, rlen - 22)
                && ps >= 200 && ps >= unpaired) {
                bmb_dv_pair_out po = {};
                po.proper = 1;
                po.tid1 = po.tid2 = c1[0].tid;
                po.pos1 = c1[0].pos; po.pos2 = c2[0].pos;
                po.strand1 = c1[0].strand; po.strand2 = c2[0].strand;
                po.ungapped1 = po.ungapped2 = 1;
                po.sc1 = sc1; po.sc2 = sc2; po.tlen = span;
                uint32_t u1, u2; bool tr1, tr2;
                uint8_t r1 = effective_rep_frac(rep1[pid], c1, 1, 0, u1, tr1);
                uint8_t r2 = effective_rep_frac(rep2[pid], c2, 1, 0, u2, tr2);
                uint8_t mq1, mq2;
                calc_pe_mapq(ps, max(38, unpaired), 0, 0,
                             sc1, 0, 0, r1, mocc1[pid], u1, tr1,
                             sc2, 0, 0, r2, mocc2[pid], u2, tr2, rlen, mq1, mq2);
                po.mq1 = mq1; po.mq2 = mq2;
                out[pid] = po;
                return;
            }
        }
    }
    uint32_t slot = atomicAdd(mid_cnt, 1u);
    mid_idx[slot] = pid;
}

// Pack the candidates requiring SW together within each threadgroup.
// Scores are indexed by mid-queue slot through pairing and rescue.
__global__ void dv_score_mid_kernel(
    const uint8_t* r1_2b, const uint8_t* r2_2b, const bmb_dv_locus* top1, const bmb_dv_locus* top2,
    const uint8_t* ref_flat, const uint64_t* contig_offs, const uint32_t* contig_lens, int rlen,
    uint16_t* rescue_scores, const uint32_t* mid_idx, const uint32_t* mid_cnt
) {
    uint32_t group = blockIdx.x, tid = threadIdx.x;
    constexpr int pairs_per_group = 32, threads = 128;
    uint64_t base = uint64_t(group) * pairs_per_group;
    uint32_t count = *mid_cnt;
    if (base >= count) return;
    __shared__ uint16_t pending[pairs_per_group * 2 * DV_TOPK];
    __shared__ uint32_t used;
    if (tid == 0) used = 0;
    __syncthreads();
    uint32_t tasks = min(uint32_t(pairs_per_group), uint32_t(count - base)) * 2 * DV_TOPK;
    for (uint32_t task = tid; task < tasks; task += threads) {
        uint64_t slot = base + task / (2 * DV_TOPK);
        int end = (task / DV_TOPK) & 1, k = task % DV_TOPK;
        uint32_t pid = mid_idx[slot];
        bmb_dv_locus c = (end ? top2 : top1)[uint64_t(pid) * DV_TOPK + k];
        if (c.tid == 0xffffffffu) continue;
        const uint8_t* raw = (end ? r2_2b : r1_2b) + uint64_t(pid) * rlen;
        int sc = ungapped_score(raw, rlen, c.strand, ref_flat + contig_offs[c.tid], int(contig_lens[c.tid]), c.pos);
        if (sc >= 0) rescue_scores[base * 2 * DV_TOPK + task] = uint16_t(sc * 2 + 1);
        else pending[atomicAdd(&used, 1u)] = uint16_t(task);
    }
    __syncthreads();
    uint32_t n = used;
    for (uint32_t i = tid; i < n; i += threads) {
        uint32_t task = pending[i], pid = mid_idx[base + task / (2 * DV_TOPK)];
        int end = (task / DV_TOPK) & 1, k = task % DV_TOPK;
        bmb_dv_locus c = (end ? top2 : top1)[uint64_t(pid) * DV_TOPK + k];
        const uint8_t* raw = (end ? r2_2b : r1_2b) + uint64_t(pid) * rlen;
        int sc = dv_banded_score<16>(raw, rlen, c.strand, ref_flat + contig_offs[c.tid], int(contig_lens[c.tid]), c.pos);
        rescue_scores[base * 2 * DV_TOPK + task] = uint16_t(sc * 2);
    }
}

__global__ void dv_score_and_pair_fast_kernel(
    const bmb_dv_locus* __restrict__ top1, const bmb_dv_locus* __restrict__ top2,
    const uint8_t* __restrict__ rep1, const uint8_t* __restrict__ rep2,
    const uint8_t* __restrict__ mocc1, const uint8_t* __restrict__ mocc2,
    int rlen,
    uint32_t* __restrict__ slow_idx, uint32_t* __restrict__ slow_cnt,
    bmb_dv_pair_out* __restrict__ out, int pestat_low, int pestat_high,
    const int16_t* __restrict__ isz_pen, const uint16_t* __restrict__ rescue_scores,
    const uint32_t* mid_idx, const uint32_t* mid_cnt
) {
    uint32_t slot = blockIdx.x * blockDim.x + threadIdx.x;
    if (slot >= *mid_cnt) return;
    uint32_t pid = mid_idx[slot];
    const bmb_dv_locus* c1 = top1 + (size_t)pid * DV_TOPK;
    const bmb_dv_locus* c2 = top2 + (size_t)pid * DV_TOPK;

    const uint16_t* saved = rescue_scores + uint64_t(slot) * 2 * DV_TOPK;
    int sc1[DV_TOPK], sc2[DV_TOPK];
    uint8_t ug1[DV_TOPK], ug2[DV_TOPK];
    int n1 = 0, n2 = 0;
    for (int i = 0; i < DV_TOPK; ++i) {
        if (c1[i].tid == 0xFFFFFFFFU) break;
        sc1[i] = saved[i] >> 1;
        ug1[i] = saved[i] & 1;
        n1++;
    }
    for (int j = 0; j < DV_TOPK; ++j) {
        if (c2[j].tid == 0xFFFFFFFFU) break;
        sc2[j] = saved[DV_TOPK + j] >> 1;
        ug2[j] = saved[DV_TOPK + j] & 1;
        n2++;
    }

    // Two-pass exact winner & distinct runner-up selection (deterministic hash tie-break).
    int b1 = -1, s1_best = 0, s1_sub = 0, n1_sub = 0;
    uint64_t b1_h = UINT64_MAX;
    for (int i = 0; i < n1; ++i) {
        uint64_t h = pair_tie_hash(pid, c1[i].tid, c1[i].pos, (int32_t)c1[i].strand);
        if (sc1[i] > s1_best || (sc1[i] == s1_best && b1 >= 0 && h < b1_h)) { s1_best = sc1[i]; b1 = i; b1_h = h; }
    }
    if (b1 >= 0) {
        for (int i = 0; i < n1; ++i) {
            if (i == b1) continue;
            if (c1[i].tid != c1[b1].tid || c1[i].strand != c1[b1].strand || abs(c1[i].pos - c1[b1].pos) > 50) {
                if (sc1[i] > s1_sub) s1_sub = sc1[i];
                if (sc1[i] >= s1_best - 10) n1_sub++;
            }
        }
    }

    int b2 = -1, s2_best = 0, s2_sub = 0, n2_sub = 0;
    uint64_t b2_h = UINT64_MAX;
    for (int j = 0; j < n2; ++j) {
        uint64_t h = pair_tie_hash(pid ^ 0x55555555U, c2[j].tid, c2[j].pos, (int32_t)c2[j].strand);
        if (sc2[j] > s2_best || (sc2[j] == s2_best && b2 >= 0 && h < b2_h)) { s2_best = sc2[j]; b2 = j; b2_h = h; }
    }
    if (b2 >= 0) {
        for (int j = 0; j < n2; ++j) {
            if (j == b2) continue;
            if (c2[j].tid != c2[b2].tid || c2[j].strand != c2[b2].strand || abs(c2[j].pos - c2[b2].pos) > 50) {
                if (sc2[j] > s2_sub) s2_sub = sc2[j];
                if (sc2[j] >= s2_best - 10) n2_sub++;
            }
        }
    }

    constexpr int UNPAIRED_PEN = 17;
    int best_p_sc = -1, sub_p_sc = 0, n_p_sub = 0, pi_best = -1, pj_best = -1;
    int32_t best_tlen = 0;
    uint64_t best_p_h = UINT64_MAX;
    unsigned paired1 = 0, paired2 = 0;
    for (int i = 0; i < n1; ++i) {
        if (sc1[i] < 30) continue;
        for (int j = 0; j < n2; ++j) {
            if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
            int32_t fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
            int32_t rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
            int isz = pair_span(fpos, rpos, rlen, pestat_low, pestat_high);
            if (isz < 0) continue;
            int ps = pair_score(sc1[i] + sc2[j], isz, isz_pen);
            paired1 |= 1u << i;
            paired2 |= 1u << j;
            uint64_t ph = pair_tie_hash(pid, c1[i].tid, c1[i].pos, c2[j].pos);
            if (ps > best_p_sc || (ps == best_p_sc && ph < best_p_h)) {
                best_p_sc = ps; pi_best = i; pj_best = j; best_tlen = isz; best_p_h = ph;
            }
        }
    }
    bool tied1 = false, tied2 = false;
    if (pi_best >= 0) {
        for (int i = 0; i < n1; ++i) {
            if (sc1[i] < 30) continue;
            for (int j = 0; j < n2; ++j) {
                if (i == pi_best && j == pj_best) continue;
                if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
                int32_t fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                int32_t rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
                int isz = pair_span(fpos, rpos, rlen, pestat_low, pestat_high);
                if (isz < 0) continue;
                int ps = pair_score(sc1[i] + sc2[j], isz, isz_pen);
                bool moved1 = moved(c1, i, pi_best), moved2 = moved(c2, j, pj_best);
                if (ps == best_p_sc) {
                    tied1 |= moved1;
                    tied2 |= moved2;
                }
                if (moved1 || moved2) {
                    if (ps > sub_p_sc) sub_p_sc = ps;
                    if (ps >= best_p_sc - 15) n_p_sub++;
                }
            }
        }
    }
    // Defer to compacted rescue + wide-band (+/-56) kernel when:
    //  1) pair score < 200, OR
    //  2) either winning mate scored < rlen - 25 (potential 17-56 bp indel / clip), OR
    //  3) a competitive anchor has no compatible seeded mate.
    bool need_wide = (pi_best >= 0) && (sc1[pi_best] < rlen - 22 || sc2[pj_best] < rlen - 22);
    bool need_sub_verify = false;
    if (best_p_sc < 200 || sub_p_sc < best_p_sc) {
        for (int i = 0; i < n1; ++i) {
            if (!(paired1 & (1u << i)) && sc1[i] >= max(50, s1_best - 17)) need_sub_verify = true;
        }
        for (int j = 0; j < n2; ++j) {
            if (!(paired2 & (1u << j)) && sc2[j] >= max(50, s2_best - 17)) need_sub_verify = true;
        }
    }
    if (best_p_sc < 200 || need_wide || need_sub_verify) {
        uint32_t pos = atomicAdd(slow_cnt, 1U);
        slow_idx[pos] = slot;
        return;
    }

    bmb_dv_pair_out po{};
    po.tid1 = 0xFFFFFFFFU; po.tid2 = 0xFFFFFFFFU;
    int unpaired_best = s1_best + s2_best - UNPAIRED_PEN;
    if (best_p_sc >= 60 && best_p_sc >= unpaired_best) {
        po.proper = 1;
        po.tid1 = c1[pi_best].tid; po.tid2 = c2[pj_best].tid; po.pos1 = c1[pi_best].pos; po.pos2 = c2[pj_best].pos;
        po.sc1 = (int16_t)sc1[pi_best]; po.sc2 = (int16_t)sc2[pj_best];
        po.strand1 = (uint8_t)c1[pi_best].strand; po.strand2 = (uint8_t)c2[pj_best].strand;
        po.ungapped1 = ug1[pi_best]; po.ungapped2 = ug2[pj_best];
        po.tlen = best_tlen;
        int p_sub = max(sub_p_sc, max(38, unpaired_best));
        uint32_t u1 = 0, u2 = 0; bool tr1 = false, tr2 = false;
        uint8_t r1_eff = effective_rep_frac(rep1[pid], c1, n1, pi_best, u1, tr1);
        uint8_t r2_eff = effective_rep_frac(rep2[pid], c2, n2, pj_best, u2, tr2);
        calc_pe_mapq(
            best_p_sc, p_sub, sub_p_sc, n_p_sub,
            po.sc1, winning_sub(c1, pi_best, b1, tied1, po.sc1, s1_best, s1_sub),
            n1_sub, r1_eff, mocc1[pid], u1, tr1,
            po.sc2, winning_sub(c2, pj_best, b2, tied2, po.sc2, s2_best, s2_sub),
            n2_sub, r2_eff, mocc2[pid], u2, tr2,
            rlen, po.mq1, po.mq2
        );
    } else {
        po.proper = 0;
        if (b1 >= 0 && s1_best >= 30) {
            po.tid1 = c1[b1].tid; po.pos1 = c1[b1].pos; po.sc1 = (int16_t)s1_best;
            po.strand1 = (uint8_t)c1[b1].strand; po.ungapped1 = ug1[b1];
            uint32_t u1 = 0; bool tr1 = false;
            uint8_t r1_eff = effective_rep_frac(rep1[pid], c1, n1, b1, u1, tr1);
            po.mq1 = calc_se_mapq(s1_best, s1_sub, n1_sub, r1_eff, mocc1[pid], rlen, u1, tr1);
        }
        if (b2 >= 0 && s2_best >= 30) {
            po.tid2 = c2[b2].tid; po.pos2 = c2[b2].pos; po.sc2 = (int16_t)s2_best;
            po.strand2 = (uint8_t)c2[b2].strand; po.ungapped2 = ug2[b2];
            uint32_t u2 = 0; bool tr2 = false;
            uint8_t r2_eff = effective_rep_frac(rep2[pid], c2, n2, b2, u2, tr2);
            po.mq2 = calc_se_mapq(s2_best, s2_sub, n2_sub, r2_eff, mocc2[pid], rlen, u2, tr2);
        }
    }
    out[pid] = po;
}

// Stage 2b: Compacted wide-band (+/-56) & mate-rescue kernel with unconditional runner-up
// anchor rescue and distinctness-preserving pair competition.
__global__ void dv_score_and_pair_rescue_kernel(
    const uint8_t* __restrict__ r1_2b, const uint8_t* __restrict__ r2_2b,
    const bmb_dv_locus* __restrict__ top1, const bmb_dv_locus* __restrict__ top2,
    const uint8_t* __restrict__ rep1, const uint8_t* __restrict__ rep2,
    const uint8_t* __restrict__ mocc1, const uint8_t* __restrict__ mocc2,
    const uint32_t* __restrict__ slow_idx, const uint32_t* __restrict__ slow_cnt,
    int rlen, const uint8_t* __restrict__ ref_flat,
    const uint64_t* __restrict__ contig_offs, const uint32_t* __restrict__ contig_lens,
    bmb_dv_pair_out* __restrict__ out, int pestat_low, int pestat_high,
    const int16_t* __restrict__ isz_pen, const uint16_t* __restrict__ rescue_scores, int mate_ceiling, const uint32_t* mid_idx
) {
    uint32_t n_slow = *slow_cnt;
    int lane = threadIdx.x & 31;
    for (uint32_t si = (blockIdx.x * blockDim.x + threadIdx.x) / 32; si < n_slow; si += gridDim.x * blockDim.x / 32) {
        uint32_t slot = slow_idx[si];
        uint32_t pid = mid_idx[slot];
        const uint8_t* raw1 = r1_2b + (size_t)pid * rlen;
        const uint8_t* raw2 = r2_2b + (size_t)pid * rlen;
        const bmb_dv_locus* c1 = top1 + (size_t)pid * DV_TOPK;
        const bmb_dv_locus* c2 = top2 + (size_t)pid * DV_TOPK;

        int sc1[DV_TOPK], sc2[DV_TOPK];
        uint8_t ug1[DV_TOPK], ug2[DV_TOPK];
        int n1 = 0, n2 = 0;
        const uint16_t* saved = rescue_scores + (size_t)slot * 2 * DV_TOPK;
        int t1_a = -1, t1_b = -1;
        for (int i = 0; i < DV_TOPK; ++i) {
            if (c1[i].tid == 0xFFFFFFFFU) break;
            int sc = saved[i] >> 1;
            ug1[i] = saved[i] & 1;
            sc1[i] = sc;
            if (t1_a < 0 || sc > sc1[t1_a]) { t1_b = t1_a; t1_a = i; }
            else if (t1_b < 0 || sc > sc1[t1_b]) { t1_b = i; }
            n1++;
        }
        int top1_w[2] = {t1_a, t1_b};
        for (int k = 0; k < 2; ++k) {
            int i = top1_w[k];
            if (i >= 0 && sc1[i] >= 40 && sc1[i] < rlen - 20) {
                const uint8_t* rc = ref_flat + contig_offs[c1[i].tid];
                int32_t cl = (int32_t)contig_lens[c1[i].tid];
                int wsc = dv_wave_score<56>(raw1, rlen, (uint8_t)c1[i].strand, rc, cl, c1[i].pos, lane);
                if (wsc > sc1[i]) { sc1[i] = wsc; ug1[i] = 0; }
            }
        }
        int t2_a = -1, t2_b = -1;
        for (int j = 0; j < DV_TOPK; ++j) {
            if (c2[j].tid == 0xFFFFFFFFU) break;
            int sc = saved[DV_TOPK + j] >> 1;
            ug2[j] = saved[DV_TOPK + j] & 1;
            sc2[j] = sc;
            if (t2_a < 0 || sc > sc2[t2_a]) { t2_b = t2_a; t2_a = j; }
            else if (t2_b < 0 || sc > sc2[t2_b]) { t2_b = j; }
            n2++;
        }
        int top2_w[2] = {t2_a, t2_b};
        for (int k = 0; k < 2; ++k) {
            int j = top2_w[k];
            if (j >= 0 && sc2[j] >= 40 && sc2[j] < rlen - 20) {
                const uint8_t* rc = ref_flat + contig_offs[c2[j].tid];
                int32_t cl = (int32_t)contig_lens[c2[j].tid];
                int wsc = dv_wave_score<56>(raw2, rlen, (uint8_t)c2[j].strand, rc, cl, c2[j].pos, lane);
                if (wsc > sc2[j]) { sc2[j] = wsc; ug2[j] = 0; }
            }
        }

        // Two-pass exact SE winner & distinct runner-up selection (deterministic hash tie-break)
        int b1 = -1, s1_best = 0, s1_sub = 0, n1_sub = 0;
        uint64_t b1_h = UINT64_MAX;
        for (int i = 0; i < n1; ++i) {
            uint64_t h = pair_tie_hash(pid, c1[i].tid, c1[i].pos, (int32_t)c1[i].strand);
            if (sc1[i] > s1_best || (sc1[i] == s1_best && b1 >= 0 && h < b1_h)) { s1_best = sc1[i]; b1 = i; b1_h = h; }
        }
        if (b1 >= 0) {
            for (int i = 0; i < n1; ++i) {
                if (i == b1) continue;
                if (c1[i].tid != c1[b1].tid || c1[i].strand != c1[b1].strand || abs(c1[i].pos - c1[b1].pos) > 50) {
                    if (sc1[i] > s1_sub) s1_sub = sc1[i];
                    if (sc1[i] >= s1_best - 10) n1_sub++;
                }
            }
        }

        int b2 = -1, s2_best = 0, s2_sub = 0, n2_sub = 0;
        uint64_t b2_h = UINT64_MAX;
        for (int j = 0; j < n2; ++j) {
            uint64_t h = pair_tie_hash(pid ^ 0x55555555U, c2[j].tid, c2[j].pos, (int32_t)c2[j].strand);
            if (sc2[j] > s2_best || (sc2[j] == s2_best && b2 >= 0 && h < b2_h)) { s2_best = sc2[j]; b2 = j; b2_h = h; }
        }
        if (b2 >= 0) {
            for (int j = 0; j < n2; ++j) {
                if (j == b2) continue;
                if (c2[j].tid != c2[b2].tid || c2[j].strand != c2[b2].strand || abs(c2[j].pos - c2[b2].pos) > 50) {
                    if (sc2[j] > s2_sub) s2_sub = sc2[j];
                    if (sc2[j] >= s2_best - 10) n2_sub++;
                }
            }
        }

        constexpr int UNPAIRED_PEN = 17;
        int best_p_sc = -1, sub_p_sc = 0, n_p_sub = 0, pi_best = -1, pj_best = -1;
        int32_t best_tlen = 0;
        uint64_t best_p_h = UINT64_MAX;
        unsigned paired1 = 0, paired2 = 0;
        for (int i = 0; i < n1; ++i) {
            if (sc1[i] < 30) continue;
            for (int j = 0; j < n2; ++j) {
                if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
                int32_t fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                int32_t rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
                int isz = pair_span(fpos, rpos, rlen, pestat_low, pestat_high);
                if (isz < 0) continue;
                int ps = pair_score(sc1[i] + sc2[j], isz, isz_pen);
                if (sc2[j] >= rlen - 12) paired1 |= 1u << i;
                if (sc1[i] >= rlen - 12) paired2 |= 1u << j;
                uint64_t ph = pair_tie_hash(pid, c1[i].tid, c1[i].pos, c2[j].pos);
                if (ps > best_p_sc || (ps == best_p_sc && ph < best_p_h)) {
                    best_p_sc = ps; pi_best = i; pj_best = j; best_tlen = isz; best_p_h = ph;
                }
            }
        }
        bool tied1 = false, tied2 = false;
        if (pi_best >= 0) {
            for (int i = 0; i < n1; ++i) {
                if (sc1[i] < 30) continue;
                for (int j = 0; j < n2; ++j) {
                    if (i == pi_best && j == pj_best) continue;
                    if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
                    int32_t fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                    int32_t rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
                    int isz = pair_span(fpos, rpos, rlen, pestat_low, pestat_high);
                    if (isz < 0) continue;
                    int ps = pair_score(sc1[i] + sc2[j], isz, isz_pen);
                    bool moved1 = moved(c1, i, pi_best), moved2 = moved(c2, j, pj_best);
                    if (ps == best_p_sc) {
                        tied1 |= moved1;
                        tied2 |= moved2;
                    }
                    if (moved1 || moved2) {
                        if (ps > sub_p_sc) sub_p_sc = ps;
                        if (ps >= best_p_sc - 15) n_p_sub++;
                    }
                }
            }
        }

        RescueBestState st;
        st.win_tid   = (pi_best >= 0) ? c1[pi_best].tid : 0xFFFFFFFFu;
        st.win_pos1  = (pi_best >= 0) ? c1[pi_best].pos : 0;
        st.win_pos2  = (pj_best >= 0) ? c2[pj_best].pos : 0;
        st.win_sc1   = (pi_best >= 0) ? sc1[pi_best] : 0;
        st.win_sc2   = (pj_best >= 0) ? sc2[pj_best] : 0;
        st.win_st1   = (pi_best >= 0) ? (uint8_t)c1[pi_best].strand : 0;
        st.win_st2   = (pj_best >= 0) ? (uint8_t)c2[pj_best].strand : 0;
        st.win_ug1   = (pi_best >= 0) ? ug1[pi_best] : 0;
        st.win_ug2   = (pj_best >= 0) ? ug2[pj_best] : 0;
        st.win_i1    = pi_best;
        st.win_i2    = pj_best;
        st.tied1 = tied1; st.tied2 = tied2;
        st.best_p_sc = best_p_sc;
        st.sub_p_sc  = sub_p_sc;
        st.n_p_sub   = n_p_sub;
        st.best_tlen = best_tlen;
        st.best_hash = best_p_h;

        // Visit the strongest unpaired anchors first. Seed rank breaks equal-score ties.
        for (int end = 0; end < 2; ++end) {
            const bmb_dv_locus* anchors = end == 0 ? c1 : c2;
            const int* scores = end == 0 ? sc1 : sc2;
            unsigned skip = end == 0 ? paired1 : paired2;
            int n = end == 0 ? n1 : n2;
            int threshold = max(50, (end == 0 ? s1_best : s2_best) - 17);
            RescueSeeds seeds[2];
            bool prepared[2] = {false, false};
            for (int attempt = 0; attempt < 4; ++attempt) {
                int i = -1;
                for (int k = 0; k < n; ++k) {
                    if (!(skip & (1u << k)) && scores[k] >= threshold
                        && (i < 0 || scores[k] > scores[i])) i = k;
                }
                if (i < 0) break;
                // A mate scores at most rlen before applying insert penalties.
                // Even the rescued runner-up is below this bound. Under both
                // inequalities the winner, ties, runner-up and near-tie count
                // are unchanged, so the unpaired comparison is unchanged too.
                // Later eligible anchors have equal or lower scores.
                int ceiling = scores[i] + mate_ceiling;
                if (ceiling <= st.sub_p_sc && ceiling < st.best_p_sc - 15) break;
                skip |= 1u << i;
                bmb_dv_locus anchor = anchors[i];
                uint8_t strand = (uint8_t)anchor.strand, mate_st = strand ^ 1;
                if (!prepared[mate_st]) {
                    prepare_rescue_seeds(seeds[mate_st], end == 0 ? raw2 : raw1, rlen, mate_st);
                    prepared[mate_st] = true;
                }
                int rp = 0, rsc = 0, second = 0;
                uint8_t rug = 0;
                mate_rescue_gpu(end == 0 ? raw2 : raw1, rlen, mate_st,
                                ref_flat + contig_offs[anchor.tid], (int)contig_lens[anchor.tid],
                                seeds[mate_st], lane, anchor.pos, scores[i], pestat_low, pestat_high, isz_pen,
                                rp, rsc, rug, second);
                if (rsc < 40) continue;
                if (end == 0) {
                    consider_rescued_pair(st, rlen, anchor.tid,
                        anchor.pos, scores[i], strand, ug1[i], i, rp, rsc, mate_st, rug, -1,
                        second, pid, pestat_low, pestat_high, isz_pen);
                } else {
                    consider_rescued_pair(st, rlen, anchor.tid,
                        rp, rsc, mate_st, rug, -1, anchor.pos, scores[i], strand, ug2[i], i,
                        second, pid, pestat_low, pestat_high, isz_pen);
                }
            }
        }

        bmb_dv_pair_out po{};
        po.tid1 = 0xFFFFFFFFU; po.tid2 = 0xFFFFFFFFU;
        // A rescued end also supplies an independent alignment for the unpaired hypothesis.
        int unpaired_best = max(s1_best, st.win_sc1) + max(s2_best, st.win_sc2) - UNPAIRED_PEN;
        if (st.best_p_sc >= 60 && st.best_p_sc >= unpaired_best) {
            po.proper = 1;
            po.tid1 = st.win_tid; po.tid2 = st.win_tid; po.pos1 = st.win_pos1; po.pos2 = st.win_pos2;
            po.sc1 = (int16_t)st.win_sc1; po.sc2 = (int16_t)st.win_sc2;
            po.strand1 = st.win_st1; po.strand2 = st.win_st2;
            po.ungapped1 = st.win_ug1; po.ungapped2 = st.win_ug2;
            po.tlen = st.best_tlen;
            int p_sub = max(st.sub_p_sc, max(38, unpaired_best));
            uint32_t u1 = 0, u2 = 0; bool tr1 = false, tr2 = false;
            uint8_t r1_eff = effective_rep_frac(rep1[pid], c1, n1, st.win_i1, u1, tr1);
            uint8_t r2_eff = effective_rep_frac(rep2[pid], c2, n2, st.win_i2, u2, tr2);
            calc_pe_mapq(
                st.best_p_sc, p_sub, st.sub_p_sc, st.n_p_sub,
                po.sc1, winning_sub(c1, st.win_i1, b1, st.tied1, po.sc1, s1_best, s1_sub),
                n1_sub, r1_eff, mocc1[pid], u1, tr1,
                po.sc2, winning_sub(c2, st.win_i2, b2, st.tied2, po.sc2, s2_best, s2_sub),
                n2_sub, r2_eff, mocc2[pid], u2, tr2,
                rlen, po.mq1, po.mq2
            );
        } else {
            po.proper = 0;
            if (b1 >= 0 && s1_best >= 30) {
                po.tid1 = c1[b1].tid; po.pos1 = c1[b1].pos; po.sc1 = (int16_t)s1_best;
                po.strand1 = (uint8_t)c1[b1].strand; po.ungapped1 = ug1[b1];
                uint32_t u1 = 0; bool tr1 = false;
                uint8_t r1_eff = effective_rep_frac(rep1[pid], c1, n1, b1, u1, tr1);
                po.mq1 = calc_se_mapq(s1_best, s1_sub, n1_sub, r1_eff, mocc1[pid], rlen, u1, tr1);
            }
            if (b2 >= 0 && s2_best >= 30) {
                po.tid2 = c2[b2].tid; po.pos2 = c2[b2].pos; po.sc2 = (int16_t)s2_best;
                po.strand2 = (uint8_t)c2[b2].strand; po.ungapped2 = ug2[b2];
                uint32_t u2 = 0; bool tr2 = false;
                uint8_t r2_eff = effective_rep_frac(rep2[pid], c2, n2, b2, u2, tr2);
                po.mq2 = calc_se_mapq(s2_best, s2_sub, n2_sub, r2_eff, mocc2[pid], rlen, u2, tr2);
            }
        }
        if (lane == 0) out[pid] = po;
    }
}

__global__ void dv_zero_u32_kernel(uint32_t* p) {
    *p = 0;
}

static bool detect_discrete_mode_for_device(int dev, int mode_override, cudaError_t* out_err) {
    *out_err = cudaSuccess;
    int pageable = 0, integrated = 0, uses_host_pt = 0;
    cudaError_t e = cudaDeviceGetAttribute(&pageable, cudaDevAttrPageableMemoryAccess, dev);
    if (e != cudaSuccess) { *out_err = e; return false; }
    e = cudaDeviceGetAttribute(&integrated, cudaDevAttrIntegrated, dev);
    if (e != cudaSuccess) { *out_err = e; return false; }
    e = cudaDeviceGetAttribute(&uses_host_pt, cudaDevAttrPageableMemoryAccessUsesHostPageTables, dev);
    if (e != cudaSuccess) { *out_err = e; return false; }

    // Hardware-unified pageable host access (GB10 APU or GH200 ATS). Discrete PCIe GPUs
    // running open kernel modules + HMM report pageable == 1 via PCIe page faults, not
    // coherent zero-copy access, so default them to discrete VRAM staging.
    const bool hardware_unified = (pageable != 0) && (integrated != 0 || uses_host_pt != 0);

    if (mode_override == 1) return true;
    if (mode_override == 0) {
        if (pageable == 0) {
            fprintf(stderr,
                "[dv-discrete] error: zero-copy mode is unsupported on device %d "
                "(cudaDevAttrPageableMemoryAccess == 0)\n", dev);
            *out_err = cudaErrorNotSupported;
            return false;
        }
        return false;
    }

    const char* env = getenv("BMB_DV_DISCRETE_VRAM");
    if (env && env[0] == '1' && env[1] == '\0') return true;
    if (env && env[0] == '0' && env[1] == '\0') {
        if (pageable == 0) {
            fprintf(stderr,
                "[dv-discrete] error: BMB_DV_DISCRETE_VRAM=0 is unsupported on device %d "
                "(cudaDevAttrPageableMemoryAccess == 0)\n", dev);
            *out_err = cudaErrorNotSupported;
            return false;
        }
        return false;
    }
    return !hardware_unified;
}

} // namespace

// Explicit Pass-1 alignment session bound to a borrowed `bmb_dv_index`, active CUDA device,
// and a dedicated non-blocking stream created on that device.
// On hardware-unified GPUs (`integrated == 1 || pageableMemoryAccessUsesHostPageTables == 1`),
// kernels read host buffers in place with zero VRAM allocation. On discrete PCIe GPUs (or
// `BMB_DV_DISCRETE_VRAM=1`), the session owns a private VRAM copy of the static index and
// bounded per-chunk scratch and frees them deterministically in `bmb_dv_align_session_destroy`.
struct bmb_dv_align_session_s {
    int          device = 0;
    bool         discrete = false;
    cudaStream_t stream = nullptr;

    // Borrowed host index metadata (valid for the lifetime of this session).
    bmb_dv_index host_idx{};
    uint32_t     cap_pairs = 0;

    // Device index buffers (non-null only when `discrete == true`).
    uint8_t*     d_ref_flat = nullptr;
    uint64_t*    d_contig_offs = nullptr;
    uint32_t*    d_contig_lens = nullptr;
    bmb_dv_slot* d_ht = nullptr;
    uint64_t*    d_postings = nullptr;
    bmb_dv_slot* d_ht2 = nullptr;
    uint64_t*    d_postings2 = nullptr;

    // Device per-chunk staging & scratch (non-null only when `discrete == true`).
    uint8_t*         d_r1_2b = nullptr;
    uint8_t*         d_r2_2b = nullptr;
    bmb_dv_pair_out* d_out = nullptr;
    bmb_dv_locus*    d_top1 = nullptr;
    bmb_dv_locus*    d_top2 = nullptr;
    uint8_t*         d_rep1 = nullptr;
    uint8_t*         d_rep2 = nullptr;
    uint8_t*         d_mocc1 = nullptr;
    uint8_t*         d_mocc2 = nullptr;
    uint32_t*        d_slow_idx = nullptr;
    uint32_t*        d_slow_cnt = nullptr;
    uint32_t*        d_k51_idx = nullptr;
    uint32_t*        d_k51_cnt = nullptr;
    uint16_t*        d_rescue_scores = nullptr;
    int16_t*         d_isz_pen = nullptr;
    bool             has_staged_reads = false;
};

extern "C" void bmb_dv_align_session_destroy(bmb_dv_align_session session) {
    if (!session) return;
    int prev_dev = -1;
    bool switched = false;
    if (cudaGetDevice(&prev_dev) == cudaSuccess && prev_dev != session->device) {
        if (cudaSetDevice(session->device) == cudaSuccess) switched = true;
    }
    if (session->stream)          cudaStreamDestroy(session->stream);
    if (session->d_ref_flat)      cudaFree(session->d_ref_flat);
    if (session->d_contig_offs)   cudaFree(session->d_contig_offs);
    if (session->d_contig_lens)   cudaFree(session->d_contig_lens);
    if (session->d_ht)            cudaFree(session->d_ht);
    if (session->d_postings)      cudaFree(session->d_postings);
    if (session->d_ht2)           cudaFree(session->d_ht2);
    if (session->d_postings2)     cudaFree(session->d_postings2);
    if (session->d_r1_2b)         cudaFree(session->d_r1_2b);
    if (session->d_r2_2b)         cudaFree(session->d_r2_2b);
    if (session->d_out)           cudaFree(session->d_out);
    if (session->d_top1)          cudaFree(session->d_top1);
    if (session->d_top2)          cudaFree(session->d_top2);
    if (session->d_rep1)          cudaFree(session->d_rep1);
    if (session->d_rep2)          cudaFree(session->d_rep2);
    if (session->d_mocc1)         cudaFree(session->d_mocc1);
    if (session->d_mocc2)         cudaFree(session->d_mocc2);
    if (session->d_slow_idx)      cudaFree(session->d_slow_idx);
    if (session->d_slow_cnt)      cudaFree(session->d_slow_cnt);
    if (session->d_k51_idx)       cudaFree(session->d_k51_idx);
    if (session->d_k51_cnt)       cudaFree(session->d_k51_cnt);
    if (session->d_rescue_scores) cudaFree(session->d_rescue_scores);
    if (session->d_isz_pen)       cudaFree(session->d_isz_pen);
    if (switched) cudaSetDevice(prev_dev);
    delete session;
}

extern "C" int bmb_dv_align_session_create_with_mode(
    const bmb_dv_index* idx, uint32_t cap_pairs, int mode_override, bmb_dv_align_session* out
) {
    if (!out) return (int)cudaErrorInvalidValue;
    *out = nullptr;
    if (mode_override < -1 || mode_override > 1) return (int)cudaErrorInvalidValue;
    // Cap batch size so `(n_pairs + 255) / 256` never overflows u32 or signed int grid dims.
    constexpr uint32_t MAX_CAP_PAIRS = 0x7FFFFF00u;
    if (!idx || cap_pairs == 0 || cap_pairs > MAX_CAP_PAIRS) return (int)cudaErrorInvalidValue;
    if (idx->read_len < (uint32_t)DV_K || idx->read_len > (uint32_t)DV_MAX_RLEN) return (int)cudaErrorInvalidValue;
    if (idx->ht_bits == 0 || idx->ht_bits > 30) return (int)cudaErrorInvalidValue;
    if (idx->n_contigs == 0 || !idx->ht || !idx->contig_offs || !idx->contig_lens) return (int)cudaErrorInvalidValue;
    if (idx->ref_len > 0 && !idx->ref_flat) return (int)cudaErrorInvalidValue;
    if (idx->postings_len > 0 && !idx->postings) return (int)cudaErrorInvalidValue;
    if (idx->ht2_mask != 0) {
        if (!idx->ht2 || idx->ht2_mask >= (1ULL << 28) || ((idx->ht2_mask + 1ULL) & idx->ht2_mask) != 0) {
            return (int)cudaErrorInvalidValue;
        }
    }
    if (idx->postings2_len > 0 && !idx->postings2) return (int)cudaErrorInvalidValue;

    // Checked byte-size calculations before any device allocation.
    const size_t ht_slots = (size_t)1ULL << idx->ht_bits;
    const size_t ht2_slots = idx->ht2_mask ? (size_t)(idx->ht2_mask + 1ULL) : 0;
    if (ht_slots > SIZE_MAX / sizeof(bmb_dv_slot)) return (int)cudaErrorInvalidValue;
    if (ht2_slots > SIZE_MAX / sizeof(bmb_dv_slot)) return (int)cudaErrorInvalidValue;
    if (idx->postings_len > SIZE_MAX / sizeof(uint64_t)) return (int)cudaErrorInvalidValue;
    if (idx->postings2_len > SIZE_MAX / sizeof(uint64_t)) return (int)cudaErrorInvalidValue;
    if ((size_t)idx->n_contigs > SIZE_MAX / sizeof(uint64_t)) return (int)cudaErrorInvalidValue;
    if ((size_t)cap_pairs > SIZE_MAX / (size_t)idx->read_len) return (int)cudaErrorInvalidValue;
    if ((size_t)cap_pairs > SIZE_MAX / ((size_t)DV_TOPK * sizeof(bmb_dv_locus))) return (int)cudaErrorInvalidValue;
    if ((size_t)cap_pairs > SIZE_MAX / (2ULL * (size_t)DV_TOPK * sizeof(uint16_t))) return (int)cudaErrorInvalidValue;
    if ((size_t)cap_pairs > SIZE_MAX / sizeof(bmb_dv_pair_out)) return (int)cudaErrorInvalidValue;

    // Before the discrete allocation path there is no large VRAM request.
    // Identify the failed operation even if CUDA context creation itself failed.
    auto init_failure = [](const char* op, cudaError_t status) {
        fprintf(stderr, "[bmb-dv] CUDA alignment session %s failed: %s (%d)\n",
                op, cudaGetErrorString(status), (int)status);
        return (int)status;
    };
    int dev = 0;
    cudaError_t e = cudaGetDevice(&dev);
    if (e != cudaSuccess) return init_failure("cudaGetDevice", e);
    const bool discrete = detect_discrete_mode_for_device(dev, mode_override, &e);
    if (e != cudaSuccess) return init_failure("device memory mode", e);

    bmb_dv_align_session_s* sess = new (std::nothrow) bmb_dv_align_session_s();
    if (!sess) return init_failure("host session allocation", cudaErrorMemoryAllocation);
    sess->device = dev;
    sess->discrete = discrete;
    sess->host_idx = *idx;
    sess->cap_pairs = cap_pairs;

    // Create a dedicated non-blocking stream bound to `dev` so multi-GPU callers never
    // submit across devices via a process-wide stream.
    e = cudaStreamCreateWithFlags(&sess->stream, cudaStreamNonBlocking);
    if (e != cudaSuccess) {
        bmb_dv_align_session_destroy(sess);
        return init_failure("cudaStreamCreateWithFlags", e);
    }

    if (!discrete) {
        *out = sess;
        return 0;
    }

    cudaStream_t st = sess->stream;
    struct timespec ts0{}, ts1{};
    clock_gettime(CLOCK_MONOTONIC, &ts0);

    const size_t ht_bytes = ht_slots * sizeof(bmb_dv_slot);
    const size_t post_bytes = idx->postings_len * sizeof(uint64_t);
    const size_t ht2_bytes = ht2_slots * sizeof(bmb_dv_slot);
    const size_t post2_bytes = idx->postings2_len * sizeof(uint64_t);
    const size_t coff_bytes = (size_t)idx->n_contigs * sizeof(uint64_t);
    const size_t clen_bytes = (size_t)idx->n_contigs * sizeof(uint32_t);
    const size_t read_bytes = (size_t)cap_pairs * (size_t)idx->read_len;
    const size_t top_bytes = (size_t)cap_pairs * (size_t)DV_TOPK * sizeof(bmb_dv_locus);
    const size_t out_bytes = (size_t)cap_pairs * sizeof(bmb_dv_pair_out);
    const size_t idx_bytes = (size_t)cap_pairs * sizeof(uint32_t);
    const size_t rescue_scores_bytes = (size_t)cap_pairs * 2ULL * (size_t)DV_TOPK * sizeof(uint16_t);
    const size_t isz_pen_bytes = 4096ULL * sizeof(int16_t);

    auto checked_add = [](size_t a, size_t b, size_t* sum) -> bool {
        if (b > SIZE_MAX - a) return false;
        *sum = a + b;
        return true;
    };
    size_t total_index_bytes = 0, total_vram_bytes = 0;
    bool sum_ok = checked_add(idx->ref_len, coff_bytes, &total_index_bytes)
               && checked_add(total_index_bytes, clen_bytes, &total_index_bytes)
               && checked_add(total_index_bytes, ht_bytes, &total_index_bytes)
               && checked_add(total_index_bytes, post_bytes, &total_index_bytes)
               && checked_add(total_index_bytes, ht2_bytes, &total_index_bytes)
               && checked_add(total_index_bytes, post2_bytes, &total_index_bytes)
               && checked_add(total_index_bytes, read_bytes, &total_vram_bytes)
               && checked_add(total_vram_bytes, read_bytes, &total_vram_bytes)
               && checked_add(total_vram_bytes, out_bytes, &total_vram_bytes)
               && checked_add(total_vram_bytes, top_bytes, &total_vram_bytes)
               && checked_add(total_vram_bytes, top_bytes, &total_vram_bytes)
               && checked_add(total_vram_bytes, (size_t)cap_pairs * 4, &total_vram_bytes)
               && checked_add(total_vram_bytes, idx_bytes, &total_vram_bytes)
               && checked_add(total_vram_bytes, idx_bytes, &total_vram_bytes)
               && checked_add(total_vram_bytes, rescue_scores_bytes, &total_vram_bytes)
               && checked_add(total_vram_bytes, isz_pen_bytes, &total_vram_bytes)
               && checked_add(total_vram_bytes, 2ULL * sizeof(uint32_t), &total_vram_bytes);
    if (!sum_ok) {
        bmb_dv_align_session_destroy(sess);
        return (int)cudaErrorInvalidValue;
    }

    // Preflight free VRAM before uploading the index so insufficient-VRAM cards fail cleanly
    // with an actionable message instead of halfway through `cudaMalloc`.
    size_t free_vram = 0, total_vram = 0;
    if (cudaMemGetInfo(&free_vram, &total_vram) == cudaSuccess && free_vram < total_vram_bytes) {
        fprintf(stderr,
            "[dv-discrete] insufficient VRAM on device %d: need %.2f GiB for minimizer index + scratch, "
            "only %.2f GiB free (%.2f GiB total)\n",
            dev,
            (double)total_vram_bytes / (1024.0 * 1024.0 * 1024.0),
            (double)free_vram / (1024.0 * 1024.0 * 1024.0),
            (double)total_vram / (1024.0 * 1024.0 * 1024.0));
        bmb_dv_align_session_destroy(sess);
        return (int)cudaErrorMemoryAllocation;
    }

    // Upload static index asynchronously on `st`, then synchronize `st` before returning so
    // every buffer is guaranteed resident without default-stream ordering races.
    if (idx->ref_len > 0) {
        e = cudaMalloc(&sess->d_ref_flat, idx->ref_len);
        if (e == cudaSuccess) e = cudaMemcpyAsync(sess->d_ref_flat, idx->ref_flat, idx->ref_len, cudaMemcpyHostToDevice, st);
    }
    if (e == cudaSuccess && coff_bytes > 0) {
        e = cudaMalloc(&sess->d_contig_offs, coff_bytes);
        if (e == cudaSuccess) e = cudaMemcpyAsync(sess->d_contig_offs, idx->contig_offs, coff_bytes, cudaMemcpyHostToDevice, st);
    }
    if (e == cudaSuccess && clen_bytes > 0) {
        e = cudaMalloc(&sess->d_contig_lens, clen_bytes);
        if (e == cudaSuccess) e = cudaMemcpyAsync(sess->d_contig_lens, idx->contig_lens, clen_bytes, cudaMemcpyHostToDevice, st);
    }
    if (e == cudaSuccess) {
        e = cudaMalloc(&sess->d_ht, ht_bytes);
        if (e == cudaSuccess) e = cudaMemcpyAsync(sess->d_ht, idx->ht, ht_bytes, cudaMemcpyHostToDevice, st);
    }
    if (e == cudaSuccess && post_bytes > 0) {
        e = cudaMalloc(&sess->d_postings, post_bytes);
        if (e == cudaSuccess) e = cudaMemcpyAsync(sess->d_postings, idx->postings, post_bytes, cudaMemcpyHostToDevice, st);
    }
    if (e == cudaSuccess && ht2_bytes > 0) {
        e = cudaMalloc(&sess->d_ht2, ht2_bytes);
        if (e == cudaSuccess) e = cudaMemcpyAsync(sess->d_ht2, idx->ht2, ht2_bytes, cudaMemcpyHostToDevice, st);
    }
    if (e == cudaSuccess && post2_bytes > 0) {
        e = cudaMalloc(&sess->d_postings2, post2_bytes);
        if (e == cudaSuccess) e = cudaMemcpyAsync(sess->d_postings2, idx->postings2, post2_bytes, cudaMemcpyHostToDevice, st);
    }
    // Allocate bounded per-chunk device staging and scratch buffers.
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_r1_2b, read_bytes);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_r2_2b, read_bytes);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_out, out_bytes);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_top1, top_bytes);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_top2, top_bytes);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_rep1, cap_pairs);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_rep2, cap_pairs);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_mocc1, cap_pairs);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_mocc2, cap_pairs);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_slow_idx, idx_bytes);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_slow_cnt, sizeof(uint32_t));
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_k51_idx, idx_bytes);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_k51_cnt, sizeof(uint32_t));
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_rescue_scores, rescue_scores_bytes);
    if (e == cudaSuccess) e = cudaMalloc(&sess->d_isz_pen, isz_pen_bytes);

    // Always synchronize `st` before either returning or tearing down on error so no
    // in-flight H2D DMA touches freed device or caller host memory.
    cudaError_t sync_err = cudaStreamSynchronize(st);
    if (e == cudaSuccess) e = sync_err;
    if (e != cudaSuccess) {
        bmb_dv_align_session_destroy(sess);
        return (int)e;
    }

    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double sec = (ts1.tv_sec - ts0.tv_sec) + (ts1.tv_nsec - ts0.tv_nsec) * 1e-9;
    fprintf(stderr, "[dv-discrete] uploaded %.2f GiB minimizer index to VRAM in %.2f s\n",
            (double)total_index_bytes / (1024.0 * 1024.0 * 1024.0), sec);
    *out = sess;
    return 0;
}

extern "C" int bmb_dv_align_session_create(
    const bmb_dv_index* idx, uint32_t cap_pairs, bmb_dv_align_session* out
) {
    return bmb_dv_align_session_create_with_mode(idx, cap_pairs, -1, out);
}

extern "C" int bmb_dv_align_session_batch(
    bmb_dv_align_session session,
    const uint8_t* r1_2b, const uint8_t* r2_2b, uint32_t n_pairs,
    const bmb_dv_align_scratch* scratch, bmb_dv_pair_out* out,
    int pestat_low, int pestat_high, const int16_t* isz_pen, int seed_reads,
    float* out_ms
) {
    if (!session) return (int)cudaErrorInvalidValue;
    if (n_pairs == 0) {
        if (out_ms) *out_ms = 0.0f;
        return 0;
    }
    if (!r1_2b || !r2_2b || !scratch || !out || !isz_pen || pestat_low < 0 || pestat_high < pestat_low) {
        return (int)cudaErrorInvalidValue;
    }
    if (!scratch->top1 || !scratch->top2 || !scratch->rep1 || !scratch->rep2
        || !scratch->mocc1 || !scratch->mocc2 || !scratch->slow_idx || !scratch->slow_cnt
        || !scratch->k51_idx || !scratch->k51_cnt || !scratch->rescue_scores) {
        return (int)cudaErrorInvalidValue;
    }
    if (n_pairs > session->cap_pairs || n_pairs > scratch->cap_pairs) return (int)cudaErrorInvalidValue;

    int cur_dev = -1;
    cudaError_t dev_err = cudaGetDevice(&cur_dev);
    if (dev_err != cudaSuccess) return (int)dev_err;
    if (cur_dev != session->device) return (int)cudaErrorInvalidDevice;

    const bmb_dv_index* idx = &session->host_idx;
    const bool discrete = session->discrete;
    if (discrete && !seed_reads && !session->has_staged_reads) {
        return (int)cudaErrorInvalidValue;
    }
    cudaStream_t st = session->stream;
    uint64_t ht_mask = (1ULL << idx->ht_bits) - 1ULL;
    int rlen = (int)idx->read_len;
    int blocks = (int)(((uint64_t)n_pairs + 255ULL) / 256ULL);
    int repeat_blocks = (int)min((uint32_t)max(128, blocks), 4096U);
    int slow_blocks = (int)min((uint32_t)max(64, blocks / 2), 4096U);

    const uint8_t*     k_r1 = discrete ? session->d_r1_2b : r1_2b;
    const uint8_t*     k_r2 = discrete ? session->d_r2_2b : r2_2b;
    const uint8_t*     k_ref = discrete ? session->d_ref_flat : idx->ref_flat;
    const uint64_t*    k_coffs = discrete ? session->d_contig_offs : idx->contig_offs;
    const uint32_t*    k_clens = discrete ? session->d_contig_lens : idx->contig_lens;
    const bmb_dv_slot* k_ht = discrete ? session->d_ht : idx->ht;
    const uint64_t*    k_post = discrete ? session->d_postings : idx->postings;
    const bmb_dv_slot* k_ht2 = discrete ? session->d_ht2 : idx->ht2;
    const uint64_t*    k_post2 = discrete ? session->d_postings2 : idx->postings2;
    bmb_dv_locus*      k_top1 = discrete ? session->d_top1 : scratch->top1;
    bmb_dv_locus*      k_top2 = discrete ? session->d_top2 : scratch->top2;
    uint8_t*           k_rep1 = discrete ? session->d_rep1 : scratch->rep1;
    uint8_t*           k_rep2 = discrete ? session->d_rep2 : scratch->rep2;
    uint8_t*           k_mocc1 = discrete ? session->d_mocc1 : scratch->mocc1;
    uint8_t*           k_mocc2 = discrete ? session->d_mocc2 : scratch->mocc2;
    uint32_t*          k_slow_idx = discrete ? session->d_slow_idx : scratch->slow_idx;
    uint32_t*          k_slow_cnt = discrete ? session->d_slow_cnt : scratch->slow_cnt;
    uint32_t*          k_k51_idx = discrete ? session->d_k51_idx : scratch->k51_idx;
    uint32_t*          k_k51_cnt = discrete ? session->d_k51_cnt : scratch->k51_cnt;
    uint16_t*          k_rescue_scores = discrete ? session->d_rescue_scores : scratch->rescue_scores;
    const int16_t*     k_isz_pen = discrete ? session->d_isz_pen : isz_pen;
    bmb_dv_pair_out*   k_out = discrete ? session->d_out : out;

    static const bool prof_enabled = (getenv("BMB_DV_PROFILE") != nullptr);

    cudaEvent_t ev0 = nullptr, ev1 = nullptr;
    cudaEvent_t pe[9] = {};
    if (prof_enabled) {
        for (int i = 0; i < 9; ++i) cudaEventCreate(&pe[i]);
        cudaEventRecord(pe[0], st);
    }
    if (out_ms) {
        cudaError_t e = cudaEventCreate(&ev0);
        if (e != cudaSuccess) {
            if (prof_enabled) for (int i = 0; i < 9; ++i) cudaEventDestroy(pe[i]);
            return (int)e;
        }
        e = cudaEventCreate(&ev1);
        if (e != cudaSuccess) {
            cudaEventDestroy(ev0);
            if (prof_enabled) for (int i = 0; i < 9; ++i) cudaEventDestroy(pe[i]);
            return (int)e;
        }
        cudaEventRecord(ev0, st);
    }

    if (discrete) {
        cudaError_t ce = cudaMemcpyAsync(session->d_isz_pen, isz_pen, 4096ULL * sizeof(int16_t), cudaMemcpyHostToDevice, st);
        if (ce == cudaSuccess && seed_reads) {
            size_t read_bytes = (size_t)n_pairs * (size_t)rlen;
            ce = cudaMemcpyAsync((void*)k_r1, r1_2b, read_bytes, cudaMemcpyHostToDevice, st);
            if (ce == cudaSuccess) ce = cudaMemcpyAsync((void*)k_r2, r2_2b, read_bytes, cudaMemcpyHostToDevice, st);
        }
        if (ce != cudaSuccess) {
            // Drain any in-flight earlier H2D copy before returning.
            cudaStreamSynchronize(st);
            if (prof_enabled) for (int i = 0; i < 9; ++i) cudaEventDestroy(pe[i]);
            if (out_ms) { cudaEventDestroy(ev0); cudaEventDestroy(ev1); }
            return (int)ce;
        }
    }

    auto read_dev_u32 = [&](const uint32_t* p) -> uint32_t {
        if (!discrete) return *p;
        uint32_t v = 0;
        cudaMemcpy(&v, p, sizeof(uint32_t), cudaMemcpyDeviceToHost);
        return v;
    };

    uint32_t slow_count[2] = {}, k51_count[2] = {};
    if (seed_reads) {
        for (int mate = 0; mate < 2; ++mate) {
            const uint8_t* reads = mate ? k_r2 : k_r1;
            bmb_dv_locus* top = mate ? k_top2 : k_top1;
            uint8_t* rep = mate ? k_rep2 : k_rep1;
            uint8_t* mocc = mate ? k_mocc2 : k_mocc1;
            dv_zero_u32_kernel<<<1, 1, 0, st>>>(k_slow_cnt);
            dv_zero_u32_kernel<<<1, 1, 0, st>>>(k_k51_cnt);
            dv_seed_unique_kernel<<<blocks, 256, 0, st>>>(
                reads, n_pairs, rlen, k_ht, ht_mask, idx->max_occ,
                top, rep, mocc, k_slow_idx, k_slow_cnt);
            if (prof_enabled) cudaEventRecord(pe[3 * mate + 1], st);
            dv_seed_repeat_kernel<<<repeat_blocks, 64, 0, st>>>(
                reads, rlen, k_ht, ht_mask, k_post, idx->max_occ,
                k_slow_idx, k_slow_cnt, top, rep, mocc,
                k_k51_idx, k_k51_cnt);
            if (prof_enabled) cudaEventRecord(pe[3 * mate + 2], st);
            if (idx->ht2_mask) {
                dv_seed_k51_kernel<<<repeat_blocks, 64, 0, st>>>(
                    reads, rlen, k_ht2, idx->ht2_mask, k_post2, idx->max_occ2,
                    k_k51_idx, k_k51_cnt, top, rep, mocc);
            }
            if (prof_enabled) {
                cudaEventRecord(pe[3 * mate + 3], st);
                cudaStreamSynchronize(st);
                slow_count[mate] = read_dev_u32(k_slow_cnt);
                k51_count[mate] = read_dev_u32(k_k51_cnt);
            }
        }
    } else if (prof_enabled) {
        for (int i = 1; i <= 6; ++i) cudaEventRecord(pe[i], st);
    }

    // Stage 2a + 2b: Fast-path pair scoring -> compacted mate rescue (reuses slow_idx/slow_cnt)
    dv_zero_u32_kernel<<<1, 1, 0, st>>>(k_slow_cnt);
    dv_zero_u32_kernel<<<1, 1, 0, st>>>(k_k51_cnt);
    dv_pair_unique_kernel<<<blocks, 256, 0, st>>>(
        k_r1, k_r2, k_top1, k_top2,
        k_rep1, k_rep2, k_mocc1, k_mocc2,
        n_pairs, rlen, k_ref, k_coffs, k_clens,
        k_k51_idx, k_k51_cnt, k_out, pestat_low, pestat_high, k_isz_pen
    );
    dv_score_mid_kernel<<<(uint64_t(n_pairs) + 31) / 32, 128, 0, st>>>(
        k_r1, k_r2, k_top1, k_top2,
        k_ref, k_coffs, k_clens, rlen, k_rescue_scores,
        k_k51_idx, k_k51_cnt
    );
    dv_score_and_pair_fast_kernel<<<blocks, 256, 0, st>>>(
        k_top1, k_top2,
        k_rep1, k_rep2, k_mocc1, k_mocc2,
        rlen,
        k_slow_idx, k_slow_cnt, k_out, pestat_low, pestat_high, k_isz_pen, k_rescue_scores,
        k_k51_idx, k_k51_cnt
    );
    if (prof_enabled) cudaEventRecord(pe[7], st);
    int mate_ceiling = rlen;
    for (int j = 0; j < 4096; ++j) mate_ceiling = max(mate_ceiling, rlen - int(isz_pen[j]));
    dv_score_and_pair_rescue_kernel<<<slow_blocks, 128, 0, st>>>(
        k_r1, k_r2, k_top1, k_top2,
        k_rep1, k_rep2, k_mocc1, k_mocc2,
        k_slow_idx, k_slow_cnt, rlen, k_ref,
        k_coffs, k_clens, k_out, pestat_low, pestat_high, k_isz_pen, k_rescue_scores, mate_ceiling, k_k51_idx
    );
    if (prof_enabled) cudaEventRecord(pe[8], st);

    cudaError_t copy_err = cudaSuccess;
    if (discrete) {
        copy_err = cudaMemcpyAsync(out, k_out, (size_t)n_pairs * sizeof(bmb_dv_pair_out), cudaMemcpyDeviceToHost, st);
    }

    if (out_ms) cudaEventRecord(ev1, st);
    cudaError_t launch_err = cudaGetLastError();
    cudaError_t err = cudaStreamSynchronize(st);
    if (copy_err != cudaSuccess && err == cudaSuccess) err = copy_err;
    if (launch_err != cudaSuccess && err == cudaSuccess) err = launch_err;
    if (discrete && seed_reads && err == cudaSuccess) {
        session->has_staged_reads = true;
    }
    if (prof_enabled) {
        uint32_t pair_slow = read_dev_u32(k_slow_cnt);
        float t[8] = {};
        for (int i = 0; i < 8; ++i) cudaEventElapsedTime(&t[i], pe[i], pe[i + 1]);
        fprintf(stderr,
            "[dv-gpu-prof] n=%u | r1_u=%.1fms r1_rep=%.1fms(%u) r1_k51=%.1fms(%u) | r2_u=%.1fms r2_rep=%.1fms(%u) r2_k51=%.1fms(%u) | pair_fast=%.1fms pair_resc=%.1fms(%u) | sum=%.1fms\n",
            n_pairs, t[0], t[1], slow_count[0], t[2], k51_count[0], t[3], t[4], slow_count[1], t[5], k51_count[1], t[6], t[7], pair_slow,
            t[0]+t[1]+t[2]+t[3]+t[4]+t[5]+t[6]+t[7]);
        for (int i = 0; i < 9; ++i) cudaEventDestroy(pe[i]);
    }
    if (out_ms) {
        if (err == cudaSuccess) cudaEventElapsedTime(out_ms, ev0, ev1);
        cudaEventDestroy(ev0);
        cudaEventDestroy(ev1);
    }
    return (int)err;
}

extern "C" int bmb_dv_minalign_batch(
    bmb_stream stream, const bmb_dv_index* idx,
    const uint8_t* r1_2b, const uint8_t* r2_2b, uint32_t n_pairs,
    const bmb_dv_align_scratch* scratch, bmb_dv_pair_out* out,
    int pestat_low, int pestat_high, const int16_t* isz_pen,
    int seed_reads, float* out_ms
) {
    if (n_pairs == 0) {
        if (out_ms) *out_ms = 0.0f;
        return 0;
    }
    if (!idx || !scratch) return (int)cudaErrorInvalidValue;
    // Preserve ordering with any prior work queued on the caller's stream before
    // running on the scoped session's private stream.
    cudaError_t sync_err = cudaStreamSynchronize(static_cast<cudaStream_t>(stream));
    if (sync_err != cudaSuccess) return (int)sync_err;
    bmb_dv_align_session sess = nullptr;
    int rc = bmb_dv_align_session_create(idx, scratch->cap_pairs, &sess);
    if (rc != 0) return rc;
    rc = bmb_dv_align_session_batch(
        sess, r1_2b, r2_2b, n_pairs, scratch, out,
        pestat_low, pestat_high, isz_pen, seed_reads, out_ms
    );
    bmb_dv_align_session_destroy(sess);
    return rc;
}
