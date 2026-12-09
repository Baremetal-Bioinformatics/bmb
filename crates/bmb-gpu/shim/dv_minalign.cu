// Split two-stage GPU minimizer aligner for `bmb run --caller deepvariant`.
//
// Operates directly on 2 MiB-aligned THP HostBuf memory (no cudaHostRegister,
// no large cudaMalloc). Matches Rung 3C exact algorithm:
// - Stage 1a (`dv_seed_unique_kernel`): pure-register fast path for ~85% unique
//   reads (zero LTAB stack allocation). Non-unique reads append to `slow_idx`.
// - Stage 1b (`dv_seed_repeat_kernel`): rarest-first (occ ascending) seeding
//   into a 128-slot O(1) open-addressed local table (zero eviction, TOPK=8).
// - Stage 2 (`dv_score_and_pair_kernel`): ungapped fast path + banded +/-16
//   BWA-MEM SW + paired-end pairing + +/-1 kb 11-mer mate rescue with honest
//   runner-up rescue + BWA-MEM-inspired paired/diverged-repeat MAPQ calibration.
#include "bmb_gpu.h"
#include <cuda_runtime.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

namespace {

constexpr int DV_K = 21;
constexpr int DV_W = 11;
constexpr uint64_t DV_KMASK = (1ULL << (2 * DV_K)) - 1ULL;
constexpr int DV_TOPK = 8;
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

__device__ static inline int extract_read_minimizers(
    const uint8_t* __restrict__ seq, int rlen,
    uint64_t* m_kmer, uint16_t* m_qpos, uint8_t* m_strand
) {
    int n_min = 0;
    uint64_t fwd = 0, rev = 0;
    int valid = 0;
    uint64_t buf_h[DV_W], buf_k[DV_W];
    uint16_t buf_p[DV_W];
    uint8_t buf_s[DV_W];
    int bpos = 0, bcnt = 0, midx = -1;
    uint64_t mh = UINT64_MAX;
    uint16_t last_p = 0xFFFF;

    for (int i = 0; i < rlen; ++i) {
        uint8_t b = seq[i];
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
                m_kmer[n_min] = buf_k[midx];
                m_qpos[n_min] = buf_p[midx];
                m_strand[n_min] = buf_s[midx];
                last_p = buf_p[midx];
                n_min++;
            }
        }
        bpos = (bpos + 1 == DV_W) ? 0 : bpos + 1;
    }
    return n_min;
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
    int nu = 0, n_u = 0, n_valid = 0, n_rep = 0, n_min = 0;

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
                            if (diag == up[f]) { if (um[f] < 250) um[f]++; }
                            else if (um[f] <= 1) { up[f] = diag; um[f] = 1; }
                            else um[f]--;
                        } else if (nu < 4) {
                            uk[nu] = bk; up[nu] = diag; uc[nu] = 1; um[nu] = 1; nu++;
                        }
                    }
                }
            }
        }
        bpos = (bpos + 1 == DV_W) ? 0 : bpos + 1;
    }

    if (n_u >= 4 && nu > 0) {
        int best_i = 0, sec_c = 0;
        for (int i = 1; i < nu; ++i) {
            if (uc[i] > uc[best_i]) { sec_c = uc[best_i]; best_i = i; }
            else if (uc[i] > sec_c) sec_c = uc[i];
        }
        if (uc[best_i] >= 4 && sec_c <= 1 && (n_u * 2 >= n_valid || uc[best_i] >= 8)) {
            bmb_dv_locus top[DV_TOPK];
            for (int t = 0; t < DV_TOPK; ++t) top[t] = {0xFFFFFFFFU, 0, 0, 0, 0};
            for (int i = 0; i < nu; ++i) {
                bmb_dv_locus cand{(uint32_t)(uk[i] >> 25), up[i], uc[i], (uint16_t)((uk[i] >> 24) & 1ULL), 0};
                int p = DV_TOPK - 1;
                if (cand.score <= top[p].score) continue;
                while (p > 0 && cand.score > top[p - 1].score) { top[p] = top[p - 1]; p--; }
                top[p] = cand;
            }
            for (int t = 0; t < DV_TOPK; ++t) out_top[(size_t)rid * DV_TOPK + t] = top[t];
            // Uniquely anchored read (>=4 occ==1 seeds on winning locus, <=1 elsewhere):
            // matches BWA-MEM SMEM behavior in diverged Alu/LINE regions (frac_rep = 0).
            out_rep_frac[rid] = 0;
            out_min_occ[rid] = 1;
            return;
        }
    }

    // Queue non-unique / low-seed read for Stage 1b (LTAB=128).
    uint32_t pos = atomicAdd(slow_cnt, 1U);
    slow_idx[pos] = rid;
}

// Stage 1b: Warp-cooperative (1 warp = 1 repeat read) rarest-first 128-slot
// open-addressed table living 100% in on-chip __shared__ SRAM (zero local-memory
// spills, 32-way parallel `ht` probing, 32-wide coalesced `postings` expansion,
// zero cross-read warp divergence on high-occ LINE-1/Alu repeats).
__global__ void dv_seed_repeat_kernel(
    const uint8_t* __restrict__ reads2b, int rlen,
    const bmb_dv_slot* __restrict__ ht, uint64_t ht_mask,
    const uint64_t* __restrict__ postings, uint32_t max_occ,
    const uint32_t* __restrict__ slow_idx, const uint32_t* __restrict__ slow_cnt,
    bmb_dv_locus* __restrict__ out_top, uint8_t* __restrict__ out_rep_frac,
    uint8_t* __restrict__ out_min_occ
) {
    constexpr int WARPS_PER_BLK = 8; // 256 threads/block
    constexpr int LTAB = 128;
    constexpr uint32_t LMASK = LTAB - 1;

    __shared__ uint64_t s_key[WARPS_PER_BLK][LTAB];
    __shared__ int32_t  s_pos[WARPS_PER_BLK][LTAB];
    __shared__ uint32_t s_cnt[WARPS_PER_BLK][LTAB];
    __shared__ uint32_t s_ucnt[WARPS_PER_BLK][LTAB];
    __shared__ uint8_t  s_first_oi[WARPS_PER_BLK][LTAB];
    __shared__ uint64_t s_blk_bk[WARPS_PER_BLK][32];
    __shared__ int32_t  s_blk_diag[WARPS_PER_BLK][32];
    __shared__ uint64_t s_kmer[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint64_t s_val[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint32_t s_occ[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint16_t s_qpos[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint8_t  s_strand[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint8_t  s_ord[WARPS_PER_BLK][DV_MAX_MIN];
    __shared__ uint32_t s_nused[WARPS_PER_BLK];
    __shared__ uint32_t s_max_cnt[WARPS_PER_BLK];
    __shared__ int      s_meta[WARPS_PER_BLK][3]; // [n_min, n_valid, n_rep]

    const int w = threadIdx.x >> 5;
    const int lane = threadIdx.x & 31;
    const uint32_t warp_global = (uint32_t)(blockIdx.x * WARPS_PER_BLK + w);
    const uint32_t total_warps = (uint32_t)(gridDim.x * WARPS_PER_BLK);
    const uint32_t n_slow = *slow_cnt;

    for (uint32_t si = warp_global; si < n_slow; si += total_warps) {
        uint32_t rid = slow_idx[si];
        const uint8_t* seq = reads2b + (size_t)rid * rlen;

        // Clear shared LTAB in parallel across all 32 lanes
        for (int i = lane; i < LTAB; i += 32) {
            s_key[w][i] = UINT64_MAX;
            s_pos[w][i] = 0;
            s_cnt[w][i] = 0U;
            s_ucnt[w][i] = 0U;
            s_first_oi[w][i] = 255U;
        }
        if (lane == 0) {
            s_meta[w][0] = extract_read_minimizers(seq, rlen, s_kmer[w], s_qpos[w], s_strand[w]);
            s_nused[w] = 0U;
            s_max_cnt[w] = 0U;
        }
        __syncwarp();

        int n_min = s_meta[w][0];
        // 32-way parallel hash-table probing across all minimizers of this read
        for (int m = lane; m < n_min; m += 32) {
            uint64_t k = s_kmer[w][m], target = k + 1ULL;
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

        // Sort valid minimizers by occ ascending (n_valid <= 40)
        if (lane == 0) {
            int n_valid = 0, n_rep = 0;
            for (int m = 0; m < n_min; ++m) {
                uint32_t occ = s_occ[w][m];
                if (occ > max_occ) { n_rep++; continue; }
                if (occ == 0) continue;
                int ins = n_valid++;
                while (ins > 0 && occ < s_occ[w][s_ord[w][ins - 1]]) {
                    s_ord[w][ins] = s_ord[w][ins - 1];
                    ins--;
                }
                s_ord[w][ins] = (uint8_t)m;
            }
            s_meta[w][1] = n_valid;
            s_meta[w][2] = n_rep;
        }
        __syncwarp();

        int n_valid = s_meta[w][1];
        int n_rep = s_meta[w][2];

        // 32-wide coalesced posting fetch into __shared__ staging + deterministic
        // lane-0 sequential insertion into LTAB (zero atomic races at the 104-entry
        // admission cap or 24-slot probe limit). Each bucket tracks the smallest
        // diagonal among postings of the rarest minimizer (`s_first_oi`) that
        // admitted it, independent of posting order within a k-mer.
        for (int oi = 0; oi < n_valid; ++oi) {
            int m = s_ord[w][oi];
            uint32_t occ = s_occ[w][m];
            if (oi >= 8 && s_max_cnt[w] >= 8U && occ > 48U) break;
            uint64_t val = s_val[w][m];
            uint32_t qpos = s_qpos[w][m], qst = s_strand[w][m];

            for (uint32_t base = 0; base < occ; base += 32U) {
                uint32_t j = base + (uint32_t)lane;
                if (j < occ) {
                    uint64_t hit = (occ == 1U) ? val : __ldg(postings + val + j);
                    uint32_t tid = (uint32_t)(hit >> 33);
                    int32_t rpos = (int32_t)((hit >> 1) & 0xFFFFFFFFULL);
                    uint32_t rst = (uint32_t)(hit & 1ULL), is_rev = (rst ^ qst);
                    int32_t diag = is_rev ? (rpos - (rlen - DV_K - (int32_t)qpos)) : (rpos - (int32_t)qpos);
                    if (diag < 0) diag = 0;
                    s_blk_bk[w][lane] = (uint64_t(tid) << 25) | (uint64_t(is_rev) << 24) | (uint64_t(diag >> 7) & 0xFFFFFFULL);
                    s_blk_diag[w][lane] = diag;
                }
                __syncwarp();
                if (lane == 0) {
                    uint32_t n_chunk = min(32U, occ - base);
                    for (uint32_t ci = 0; ci < n_chunk; ++ci) {
                        uint64_t bk = s_blk_bk[w][ci];
                        int32_t diag = s_blk_diag[w][ci];
                        uint32_t h = (uint32_t)((bk ^ (bk >> 13) ^ (bk >> 27)) & LMASK);
                        for (int pr = 0; pr < 24; ++pr) {
                            uint32_t sl = (h + (uint32_t)pr) & LMASK;
                            uint64_t sk = s_key[w][sl];
                            if (sk == bk) {
                                if (s_first_oi[w][sl] == (uint8_t)oi && diag < s_pos[w][sl]) {
                                    s_pos[w][sl] = diag;
                                }
                                uint32_t nc = ++s_cnt[w][sl];
                                if (occ == 1U) ++s_ucnt[w][sl];
                                if (nc > s_max_cnt[w]) s_max_cnt[w] = nc;
                                break;
                            }
                            if (sk == UINT64_MAX) {
                                if (s_nused[w] >= 104U) break;
                                s_key[w][sl] = bk;
                                s_pos[w][sl] = diag;
                                s_first_oi[w][sl] = (uint8_t)oi;
                                ++s_nused[w];
                                uint32_t nc = ++s_cnt[w][sl];
                                if (occ == 1U) ++s_ucnt[w][sl];
                                if (nc > s_max_cnt[w]) s_max_cnt[w] = nc;
                                break;
                            }
                        }
                    }
                }
                __syncwarp();
            }
        }

        if (lane == 0) {
            auto locus_better = [](const bmb_dv_locus& a, const bmb_dv_locus& b) -> bool {
                if (a.score != b.score) return a.score > b.score;
                if (a.tid != b.tid) return a.tid < b.tid;
                if (a.pos != b.pos) return a.pos < b.pos;
                return a.strand < b.strand;
            };
            bmb_dv_locus top[DV_TOPK];
            uint32_t top_u[DV_TOPK];
            for (int t = 0; t < DV_TOPK; ++t) {
                top[t] = {0xFFFFFFFFU, 0, 0, 0, 0};
                top_u[t] = 0U;
            }
            for (int sl = 0; sl < LTAB; ++sl) {
                uint64_t bk = s_key[w][sl];
                if (bk == UINT64_MAX) continue;
                uint16_t c = (uint16_t)min(250U, s_cnt[w][sl]);
                bmb_dv_locus cand{(uint32_t)(bk >> 25), s_pos[w][sl], c, (uint16_t)((bk >> 24) & 1ULL), 0};
                if (!locus_better(cand, top[DV_TOPK - 1])) continue;
                uint32_t cu = s_ucnt[w][sl];
                int p = DV_TOPK - 1;
                while (p > 0 && locus_better(cand, top[p - 1])) {
                    top[p] = top[p - 1];
                    top_u[p] = top_u[p - 1];
                    p--;
                }
                top[p] = cand;
                top_u[p] = cu;
            }
            for (int t = 0; t < DV_TOPK; ++t) out_top[(size_t)rid * DV_TOPK + t] = top[t];
            uint8_t raw_rep = (n_min > 0) ? (uint8_t)((100 * n_rep) / n_min) : 100;
            uint32_t u_best = top_u[0];
            uint32_t u_sec = 0U;
            for (int t = 1; t < DV_TOPK; ++t) {
                if (top[t].tid != 0xFFFFFFFFU &&
                    (top[t].tid != top[0].tid || abs(top[t].pos - top[0].pos) > 50)) {
                    if (top_u[t] > u_sec) u_sec = top_u[t];
                }
            }
            if (u_best >= 3U && u_sec <= 1U) {
                out_rep_frac[rid] = 0;
            } else if (u_best >= 2U && u_best >= u_sec + 2U) {
                out_rep_frac[rid] = (uint8_t)(raw_rep / 3U);
            } else {
                out_rep_frac[rid] = raw_rep;
            }
            out_min_occ[rid] = (n_valid > 0) ? (uint8_t)min(255U, s_occ[w][s_ord[w][0]]) : 255;
        }
        __syncwarp();
    }
}

__device__ static inline uint8_t oriented_base(const uint8_t* __restrict__ raw, int rlen, int i, uint8_t is_rev) {
    if (!is_rev) return __ldg(raw + i);
    uint8_t b = __ldg(raw + (rlen - 1 - i));
    return (b < 4) ? (uint8_t)(3 - b) : 4;
}

__device__ static int score_candidate_gpu(
    const uint8_t* __restrict__ raw, int rlen, uint8_t is_rev,
    const uint8_t* __restrict__ ref_contig, int32_t clen, int32_t est_pos, uint8_t& is_ungapped
) {
    is_ungapped = 0;
    if (est_pos >= 0 && est_pos + rlen <= clen) {
        const uint8_t* rp = ref_contig + est_pos;
        int sc = 0, mm = 0;
        for (int i = 0; i < rlen; ++i) {
            uint8_t qb = oriented_base(raw, rlen, i, is_rev);
            uint8_t rb = __ldg(rp + i);
            if (qb >= 4 || rb >= 4) { sc -= 1; mm++; }
            else if (qb == rb) sc += 1;
            else { sc -= 4; mm++; }
        }
        if (mm <= 2) { is_ungapped = 1; return sc; }
    }
    constexpr int B = 16, BW = 2 * B + 1;
    constexpr int16_t NEG = -15000;
    int16_t H[BW], E[BW];
    #pragma unroll
    for (int d = 0; d < BW; ++d) { H[d] = 0; E[d] = NEG; }
    int best_local = 0, best_clipped = 0;
    for (int i = 0; i < rlen; ++i) {
        uint8_t qb = oriented_base(raw, rlen, i, is_rev);
        int32_t rbase = est_pos + i - B;
        int16_t F = NEG, h_floor = -5;
        for (int d = 0; d < BW; ++d) {
            int32_t rj = rbase + d;
            int16_t sub = -1;
            if (rj >= 0 && rj < clen) {
                uint8_t rb = __ldg(ref_contig + rj);
                if (qb < 4 && rb < 4) sub = (qb == rb) ? 1 : -4;
            } else {
                sub = -4;
            }
            int16_t h_m = H[d] + sub;
            int16_t h_ins = (d + 1 < BW) ? max((int16_t)(H[d + 1] - 7), (int16_t)(E[d + 1] - 1)) : NEG;
            int16_t h = max(h_floor, max(h_m, max(h_ins, F)));
            E[d] = h_ins;
            F = max((int16_t)(h - 7), (int16_t)(F - 1));
            H[d] = h;
            if (h > best_local) best_local = h;
            if (i == rlen - 1 && h > best_clipped) best_clipped = h;
        }
    }
    return max(best_clipped, best_local - 5);
}

__device__ static void mate_rescue_gpu(
    const uint8_t* __restrict__ raw_mate, int rlen, uint8_t is_rev,
    const uint8_t* __restrict__ ref_contig, int32_t clen,
    int32_t win_start, int32_t win_end, int32_t& out_pos, int& out_sc, uint8_t& out_ungapped
) {
    out_sc = 0; out_pos = 0; out_ungapped = 0;
    if (win_start < 0) win_start = 0;
    if (win_end > clen) win_end = clen;
    if (win_end - win_start < rlen) return;
    uint32_t qk[8]; int qp[8]; int nk = 0;
    int stride = max(1, (rlen - 20) / 8);
    for (int t = 0; t < 8; ++t) {
        int off = 8 + t * stride;
        if (off + 11 > rlen) break;
        uint32_t km = 0; bool ok = true;
        for (int j = 0; j < 11; ++j) {
            uint8_t b = oriented_base(raw_mate, rlen, off + j, is_rev);
            if (b >= 4) { ok = false; break; }
            km = (km << 2) | b;
        }
        if (ok) { qk[nk] = km; qp[nk] = off; nk++; }
    }
    if (nk == 0) return;
    int32_t cand_pos[3]; int cand_hits[3] = {0, 0, 0}; int nc = 0;
    uint32_t rk = 0; int valid = 0; constexpr uint32_t MASK11 = (1U << 22) - 1U;
    for (int32_t p = win_start; p < win_end; ++p) {
        uint8_t b = __ldg(ref_contig + p);
        if (b >= 4) { valid = 0; continue; }
        rk = ((rk << 2) | b) & MASK11;
        if (++valid < 11) continue;
        int32_t rpos = p - 10;
        for (int t = 0; t < nk; ++t) if (rk == qk[t]) {
            int32_t est = max(0, rpos - qp[t]);
            int found = -1;
            for (int c = 0; c < nc; ++c) if (abs(cand_pos[c] - est) <= 16) { found = c; break; }
            if (found >= 0) cand_hits[found]++;
            else if (nc < 3) { cand_pos[nc] = est; cand_hits[nc] = 1; nc++; }
            else {
                int m = (cand_hits[1] < cand_hits[0]) ? 1 : 0;
                if (cand_hits[2] < cand_hits[m]) m = 2;
                if (cand_hits[m] <= 1) { cand_pos[m] = est; cand_hits[m] = 1; }
            }
        }
    }
    for (int c = 0; c < nc; ++c) {
        uint8_t ug = 0;
        int sc = score_candidate_gpu(raw_mate, rlen, is_rev, ref_contig, clen, cand_pos[c], ug);
        if (sc > out_sc) { out_sc = sc; out_pos = cand_pos[c]; out_ungapped = ug; }
    }
}

__device__ static inline uint8_t calc_se_mapq(int s1, int s2, int n_sub, uint8_t rep_frac, uint8_t min_occ, int rlen) {
    if (s1 < 30) return 0;
    int sub = max(s2, 19);
    if (sub >= s1) return 0;
    if (min_occ > 16 && rep_frac >= 50 && s2 == 0) return 0;
    float id_bwa = fmaxf(0.0f, 1.0f - (float)(rlen - s1) / (5.0f * (float)rlen));
    float id_len = fmaxf(0.0f, (float)s1 / (float)rlen);
    float ident  = fminf(id_bwa, id_len);
    float coef   = (rlen > 50) ? (3.912023f / logf((float)rlen)) : 1.0f; // log(50) / log(rlen)
    float tmp    = coef * ident * ident;
    float q      = 6.02f * (float)(s1 - sub) * tmp * tmp;
    if (n_sub > 0) q -= 4.343f * logf((float)(n_sub + 1));
    if (q < 0.0f) q = 0.0f;
    if (q > 60.0f) q = 60.0f;
    // Diverged repeat calibration: only relax rep_frac when a real competing locus
    // (s2 >= 30) was scored AND full-read SW shows >=12-15 pt divergence with ZERO
    // near-ties (n_sub == 0), so young multi-copy LINE-1HS / NUMTs stay suppressed.
    float eff_rep = (float)rep_frac;
    if (s2 >= 30 && n_sub == 0) {
        if (s1 - s2 >= 15) eff_rep *= 0.25f;
        else if (s1 - s2 >= 12) eff_rep *= 0.50f;
    }
    q *= (1.0f - eff_rep / 100.0f);
    return (uint8_t)(q + 0.499f);
}

__device__ static inline void calc_pe_mapq(
    int best_p_sc, int p_sub, int sub_p_sc, int n_p_sub,
    int sc1, int s1_sub, int n1_sub, uint8_t rep1, uint8_t mocc1,
    int sc2, int s2_sub, int n2_sub, uint8_t rep2, uint8_t mocc2,
    int rlen, uint8_t& out_mq1, uint8_t& out_mq2
) {
    float pid_bwa = fmaxf(0.0f, 1.0f - (float)(2 * rlen - best_p_sc) / (5.0f * (float)(2 * rlen)));
    float pid_len = fmaxf(0.0f, (float)best_p_sc / (float)(2 * rlen));
    float pident  = fminf(pid_bwa, pid_len);
    float qp = 6.02f * (float)max(0, best_p_sc - p_sub) * pident * pident;
    if (n_p_sub > 0) qp -= 4.343f * logf((float)(n_p_sub + 1));
    if (qp < 0.0f) qp = 0.0f;
    if (qp > 60.0f) qp = 60.0f;

    uint8_t q1_se = calc_se_mapq(sc1, s1_sub, n1_sub, rep1, mocc1, rlen);
    uint8_t q2_se = calc_se_mapq(sc2, s2_sub, n2_sub, rep2, mocc2, rlen);

    // Effective pair repeat fraction: relax only on clean zero-tie divergence or strong anchor.
    float er1 = (float)rep1, er2 = (float)rep2;
    if (s1_sub >= 30 && n1_sub == 0) {
        if (sc1 - s1_sub >= 15) er1 *= 0.25f;
        else if (sc1 - s1_sub >= 12) er1 *= 0.50f;
    }
    if (s2_sub >= 30 && n2_sub == 0) {
        if (sc2 - s2_sub >= 15) er2 *= 0.25f;
        else if (sc2 - s2_sub >= 12) er2 *= 0.50f;
    }
    if (q1_se >= 40 && er1 <= 10.0f) er2 *= 0.35f;
    if (q2_se >= 40 && er2 <= 10.0f) er1 *= 0.35f;
    if (sub_p_sc >= 60 && best_p_sc - sub_p_sc >= 20 && n_p_sub == 0 && (q1_se >= 10 || q2_se >= 10)) {
        er1 *= 0.35f;
        er2 *= 0.35f;
    }
    float p_scale = 1.0f - 0.5f * (er1 + er2) / 100.0f;
    int q_pair = (int)(qp * p_scale + 0.499f);

    // Never rescue a q_se==0 repeat read unless the OTHER mate is strongly anchored (q_other >= 20);
    // allow a +30 paired boost when BOTH mates independently have q_se >= 10.
    int b_mq1 = (q2_se >= 20) ? min(q_pair, (int)q1_se + 40)
              : (q1_se >= 10 && q2_se >= 10) ? min(q_pair, (int)q1_se + 30)
              : (q1_se > 0) ? min(q_pair, (int)q1_se + 10) : 0;
    int b_mq2 = (q1_se >= 20) ? min(q_pair, (int)q2_se + 40)
              : (q1_se >= 10 && q2_se >= 10) ? min(q_pair, (int)q2_se + 30)
              : (q2_se > 0) ? min(q_pair, (int)q2_se + 10) : 0;
    out_mq1 = (uint8_t)min(60, max((int)q1_se, b_mq1));
    out_mq2 = (uint8_t)min(60, max((int)q2_se, b_mq2));
}

// Stage 2a: Fast-path pair scoring (`best_p_sc >= 200` emits immediately with zero
// mate-rescue warp divergence; `best_p_sc < 200` pairs compact into `slow_idx`).
__global__ void dv_score_and_pair_fast_kernel(
    const uint8_t* __restrict__ r1_2b, const uint8_t* __restrict__ r2_2b,
    const bmb_dv_locus* __restrict__ top1, const bmb_dv_locus* __restrict__ top2,
    const uint8_t* __restrict__ rep1, const uint8_t* __restrict__ rep2,
    const uint8_t* __restrict__ mocc1, const uint8_t* __restrict__ mocc2,
    uint32_t n_pairs, int rlen, const uint8_t* __restrict__ ref_flat,
    const uint64_t* __restrict__ contig_offs, const uint32_t* __restrict__ contig_lens,
    uint32_t* __restrict__ slow_idx, uint32_t* __restrict__ slow_cnt,
    bmb_dv_pair_out* __restrict__ out
) {
    uint32_t pid = blockIdx.x * blockDim.x + threadIdx.x;
    if (pid >= n_pairs) return;
    const uint8_t* raw1 = r1_2b + (size_t)pid * rlen;
    const uint8_t* raw2 = r2_2b + (size_t)pid * rlen;
    const bmb_dv_locus* c1 = top1 + (size_t)pid * DV_TOPK;
    const bmb_dv_locus* c2 = top2 + (size_t)pid * DV_TOPK;

    int sc1[DV_TOPK], sc2[DV_TOPK];
    uint8_t ug1[DV_TOPK], ug2[DV_TOPK];
    int n1 = 0, n2 = 0;
    for (int i = 0; i < DV_TOPK; ++i) {
        if (c1[i].tid == 0xFFFFFFFFU) break;
        sc1[i] = score_candidate_gpu(raw1, rlen, (uint8_t)c1[i].strand, ref_flat + contig_offs[c1[i].tid], (int32_t)contig_lens[c1[i].tid], c1[i].pos, ug1[i]);
        n1++;
    }
    for (int j = 0; j < DV_TOPK; ++j) {
        if (c2[j].tid == 0xFFFFFFFFU) break;
        sc2[j] = score_candidate_gpu(raw2, rlen, (uint8_t)c2[j].strand, ref_flat + contig_offs[c2[j].tid], (int32_t)contig_lens[c2[j].tid], c2[j].pos, ug2[j]);
        n2++;
    }

    int b1 = -1, s1_best = 0, s1_sub = 0, n1_sub = 0;
    for (int i = 0; i < n1; ++i) {
        if (sc1[i] > s1_best) {
            if (b1 >= 0 && (c1[i].tid != c1[b1].tid || abs(c1[i].pos - c1[b1].pos) > 50)) s1_sub = s1_best;
            s1_best = sc1[i]; b1 = i;
        } else if (sc1[i] > s1_sub && (b1 < 0 || c1[i].tid != c1[b1].tid || abs(c1[i].pos - c1[b1].pos) > 50)) {
            s1_sub = sc1[i];
        }
    }
    if (b1 >= 0) for (int i = 0; i < n1; ++i) if (i != b1 && (c1[i].tid != c1[b1].tid || abs(c1[i].pos - c1[b1].pos) > 50) && sc1[i] >= s1_best - 10) n1_sub++;

    int b2 = -1, s2_best = 0, s2_sub = 0, n2_sub = 0;
    for (int j = 0; j < n2; ++j) {
        if (sc2[j] > s2_best) {
            if (b2 >= 0 && (c2[j].tid != c2[b2].tid || abs(c2[j].pos - c2[b2].pos) > 50)) s2_sub = s2_best;
            s2_best = sc2[j]; b2 = j;
        } else if (sc2[j] > s2_sub && (b2 < 0 || c2[j].tid != c2[b2].tid || abs(c2[j].pos - c2[b2].pos) > 50)) {
            s2_sub = sc2[j];
        }
    }
    if (b2 >= 0) for (int j = 0; j < n2; ++j) if (j != b2 && (c2[j].tid != c2[b2].tid || abs(c2[j].pos - c2[b2].pos) > 50) && sc2[j] >= s2_best - 10) n2_sub++;

    constexpr int UNPAIRED_PEN = 17;
    int best_p_sc = -1, sub_p_sc = 0, n_p_sub = 0, pi_best = -1, pj_best = -1;
    int32_t best_tlen = 0;
    for (int i = 0; i < n1; ++i) {
        if (sc1[i] < 30) continue;
        for (int j = 0; j < n2; ++j) {
            if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
            int32_t fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
            int32_t rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
            int32_t isz = (rpos + rlen) - fpos;
            if (isz < 0 || isz > 1500) continue;
            int ps = sc1[i] + sc2[j];
            if (ps > best_p_sc) {
                best_p_sc = ps; pi_best = i; pj_best = j; best_tlen = isz;
            }
        }
    }
    if (best_p_sc < 200) {
        uint32_t pos = atomicAdd(slow_cnt, 1U);
        slow_idx[pos] = pid;
        return;
    }
    if (pi_best >= 0) {
        for (int i = 0; i < n1; ++i) {
            if (sc1[i] < 30) continue;
            for (int j = 0; j < n2; ++j) {
                if (i == pi_best && j == pj_best) continue;
                if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
                int32_t fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                int32_t rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
                int32_t isz = (rpos + rlen) - fpos;
                if (isz < 0 || isz > 1500) continue;
                int ps = sc1[i] + sc2[j];
                bool distinct = (c1[i].tid != c1[pi_best].tid
                    || abs(c1[i].pos - c1[pi_best].pos) > 50
                    || abs(c2[j].pos - c2[pj_best].pos) > 50);
                if (distinct && ps > sub_p_sc) sub_p_sc = ps;
                if (ps >= best_p_sc - 15) n_p_sub++;
            }
        }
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
        int p_sub = (pi_best == b1 && pj_best == b2) ? max(sub_p_sc, 38) : max(sub_p_sc, max(38, unpaired_best));
        calc_pe_mapq(
            best_p_sc, p_sub, sub_p_sc, n_p_sub,
            po.sc1, s1_sub, n1_sub, rep1[pid], mocc1[pid],
            po.sc2, s2_sub, n2_sub, rep2[pid], mocc2[pid],
            rlen, po.mq1, po.mq2
        );
    } else {
        po.proper = 0;
        if (b1 >= 0 && s1_best >= 30) {
            po.tid1 = c1[b1].tid; po.pos1 = c1[b1].pos; po.sc1 = (int16_t)s1_best;
            po.strand1 = (uint8_t)c1[b1].strand; po.ungapped1 = ug1[b1];
            po.mq1 = calc_se_mapq(s1_best, s1_sub, n1_sub, rep1[pid], mocc1[pid], rlen);
        }
        if (b2 >= 0 && s2_best >= 30) {
            po.tid2 = c2[b2].tid; po.pos2 = c2[b2].pos; po.sc2 = (int16_t)s2_best;
            po.strand2 = (uint8_t)c2[b2].strand; po.ungapped2 = ug2[b2];
            po.mq2 = calc_se_mapq(s2_best, s2_sub, n2_sub, rep2[pid], mocc2[pid], rlen);
        }
    }
    out[pid] = po;
}

// Stage 2b: Compacted mate-rescue kernel for the ~5-8% of pairs with `best_p_sc < 200`.
__global__ void dv_score_and_pair_rescue_kernel(
    const uint8_t* __restrict__ r1_2b, const uint8_t* __restrict__ r2_2b,
    const bmb_dv_locus* __restrict__ top1, const bmb_dv_locus* __restrict__ top2,
    const uint8_t* __restrict__ rep1, const uint8_t* __restrict__ rep2,
    const uint8_t* __restrict__ mocc1, const uint8_t* __restrict__ mocc2,
    const uint32_t* __restrict__ slow_idx, const uint32_t* __restrict__ slow_cnt,
    int rlen, const uint8_t* __restrict__ ref_flat,
    const uint64_t* __restrict__ contig_offs, const uint32_t* __restrict__ contig_lens,
    bmb_dv_pair_out* __restrict__ out
) {
    uint32_t n_slow = *slow_cnt;
    for (uint32_t si = blockIdx.x * blockDim.x + threadIdx.x; si < n_slow; si += gridDim.x * blockDim.x) {
        uint32_t pid = slow_idx[si];
        const uint8_t* raw1 = r1_2b + (size_t)pid * rlen;
        const uint8_t* raw2 = r2_2b + (size_t)pid * rlen;
        const bmb_dv_locus* c1 = top1 + (size_t)pid * DV_TOPK;
        const bmb_dv_locus* c2 = top2 + (size_t)pid * DV_TOPK;

        int sc1[DV_TOPK], sc2[DV_TOPK];
        uint8_t ug1[DV_TOPK], ug2[DV_TOPK];
        int n1 = 0, n2 = 0;
        for (int i = 0; i < DV_TOPK; ++i) {
            if (c1[i].tid == 0xFFFFFFFFU) break;
            sc1[i] = score_candidate_gpu(raw1, rlen, (uint8_t)c1[i].strand, ref_flat + contig_offs[c1[i].tid], (int32_t)contig_lens[c1[i].tid], c1[i].pos, ug1[i]);
            n1++;
        }
        for (int j = 0; j < DV_TOPK; ++j) {
            if (c2[j].tid == 0xFFFFFFFFU) break;
            sc2[j] = score_candidate_gpu(raw2, rlen, (uint8_t)c2[j].strand, ref_flat + contig_offs[c2[j].tid], (int32_t)contig_lens[c2[j].tid], c2[j].pos, ug2[j]);
            n2++;
        }

        int b1 = -1, b1_sub = -1, s1_best = 0, s1_sub = 0, n1_sub = 0;
        for (int i = 0; i < n1; ++i) {
            if (sc1[i] > s1_best) {
                if (b1 >= 0 && (c1[i].tid != c1[b1].tid || abs(c1[i].pos - c1[b1].pos) > 50)) { s1_sub = s1_best; b1_sub = b1; }
                s1_best = sc1[i]; b1 = i;
            } else if (sc1[i] > s1_sub && (b1 < 0 || c1[i].tid != c1[b1].tid || abs(c1[i].pos - c1[b1].pos) > 50)) {
                s1_sub = sc1[i]; b1_sub = i;
            }
        }
        if (b1 >= 0) for (int i = 0; i < n1; ++i) if (i != b1 && (c1[i].tid != c1[b1].tid || abs(c1[i].pos - c1[b1].pos) > 50) && sc1[i] >= s1_best - 10) n1_sub++;

        int b2 = -1, b2_sub = -1, s2_best = 0, s2_sub = 0, n2_sub = 0;
        for (int j = 0; j < n2; ++j) {
            if (sc2[j] > s2_best) {
                if (b2 >= 0 && (c2[j].tid != c2[b2].tid || abs(c2[j].pos - c2[b2].pos) > 50)) { s2_sub = s2_best; b2_sub = b2; }
                s2_best = sc2[j]; b2 = j;
            } else if (sc2[j] > s2_sub && (b2 < 0 || c2[j].tid != c2[b2].tid || abs(c2[j].pos - c2[b2].pos) > 50)) {
                s2_sub = sc2[j]; b2_sub = j;
            }
        }
        if (b2 >= 0) for (int j = 0; j < n2; ++j) if (j != b2 && (c2[j].tid != c2[b2].tid || abs(c2[j].pos - c2[b2].pos) > 50) && sc2[j] >= s2_best - 10) n2_sub++;

        constexpr int UNPAIRED_PEN = 17;
        int best_p_sc = -1, sub_p_sc = 0, n_p_sub = 0, pi_best = -1, pj_best = -1;
        int32_t best_tlen = 0;
        for (int i = 0; i < n1; ++i) {
            if (sc1[i] < 30) continue;
            for (int j = 0; j < n2; ++j) {
                if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
                int32_t fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                int32_t rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
                int32_t isz = (rpos + rlen) - fpos;
                if (isz < 0 || isz > 1500) continue;
                int ps = sc1[i] + sc2[j];
                if (ps > best_p_sc) {
                    best_p_sc = ps; pi_best = i; pj_best = j; best_tlen = isz;
                }
            }
        }
        if (pi_best >= 0) {
            for (int i = 0; i < n1; ++i) {
                if (sc1[i] < 30) continue;
                for (int j = 0; j < n2; ++j) {
                    if (i == pi_best && j == pj_best) continue;
                    if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
                    int32_t fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                    int32_t rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
                    int32_t isz = (rpos + rlen) - fpos;
                    if (isz < 0 || isz > 1500) continue;
                    int ps = sc1[i] + sc2[j];
                    bool distinct = (c1[i].tid != c1[pi_best].tid
                        || abs(c1[i].pos - c1[pi_best].pos) > 50
                        || abs(c2[j].pos - c2[pj_best].pos) > 50);
                    if (distinct && ps > sub_p_sc) sub_p_sc = ps;
                    if (ps >= best_p_sc - 15) n_p_sub++;
                }
            }
        }

        bmb_dv_pair_out po{};
        po.tid1 = 0xFFFFFFFFU; po.tid2 = 0xFFFFFFFFU;
        bool rescued = false;
        int32_t resc_pos1 = 0, resc_pos2 = 0;
        int resc_sc1 = 0, resc_sc2 = 0;
        uint8_t resc_st1 = 0, resc_st2 = 0, resc_ug1 = 0, resc_ug2 = 0;
        uint32_t resc_tid = 0xFFFFFFFFU;

        if (b1 >= 0 && s1_best >= 70) {
            uint32_t tid = c1[b1].tid; uint8_t est_st2 = c1[b1].strand ^ 1;
            int32_t w0 = est_st2 ? (c1[b1].pos - 50) : (c1[b1].pos - 1000);
            int32_t w1 = est_st2 ? (c1[b1].pos + 1100) : (c1[b1].pos + 200);
            int32_t rp = 0; int rsc = 0; uint8_t rug = 0;
            mate_rescue_gpu(raw2, rlen, est_st2, ref_flat + contig_offs[tid], (int32_t)contig_lens[tid], w0, w1, rp, rsc, rug);
            if (rsc >= 40 && s1_best + rsc > best_p_sc) {
                rescued = true; resc_tid = tid;
                resc_pos1 = c1[b1].pos; resc_sc1 = s1_best; resc_st1 = (uint8_t)c1[b1].strand; resc_ug1 = ug1[b1];
                resc_pos2 = rp; resc_sc2 = rsc; resc_st2 = est_st2; resc_ug2 = rug;
                if (best_p_sc > sub_p_sc) sub_p_sc = best_p_sc;
                best_p_sc = s1_best + rsc;
                int32_t fp = resc_st1 ? resc_pos2 : resc_pos1, rrp = resc_st1 ? resc_pos1 : resc_pos2;
                best_tlen = (rrp + rlen) - fp;
                if (b1_sub >= 0 && s1_sub >= s1_best - 25) {
                    uint32_t stid = c1[b1_sub].tid; uint8_t sest = c1[b1_sub].strand ^ 1;
                    int32_t sw0 = sest ? (c1[b1_sub].pos - 50) : (c1[b1_sub].pos - 1000);
                    int32_t sw1 = sest ? (c1[b1_sub].pos + 1100) : (c1[b1_sub].pos + 200);
                    int32_t srp = 0; int srsc = 0; uint8_t srug = 0;
                    mate_rescue_gpu(raw2, rlen, sest, ref_flat + contig_offs[stid], (int32_t)contig_lens[stid], sw0, sw1, srp, srsc, srug);
                    if (srsc >= 40) {
                        int sps = s1_sub + srsc;
                        if (sps > best_p_sc) {
                            sub_p_sc = max(sub_p_sc, best_p_sc);
                            best_p_sc = sps; resc_tid = stid;
                            resc_pos1 = c1[b1_sub].pos; resc_sc1 = s1_sub; resc_st1 = (uint8_t)c1[b1_sub].strand; resc_ug1 = ug1[b1_sub];
                            resc_pos2 = srp; resc_sc2 = srsc; resc_st2 = sest; resc_ug2 = srug;
                            int32_t fp2 = resc_st1 ? resc_pos2 : resc_pos1, rrp2 = resc_st1 ? resc_pos1 : resc_pos2;
                            best_tlen = (rrp2 + rlen) - fp2;
                        } else if (sps > sub_p_sc) {
                            sub_p_sc = sps;
                        }
                    }
                }
            }
        }
        if (b2 >= 0 && s2_best >= 70) {
            uint32_t tid = c2[b2].tid; uint8_t est_st1 = c2[b2].strand ^ 1;
            int32_t w0 = est_st1 ? (c2[b2].pos - 50) : (c2[b2].pos - 1000);
            int32_t w1 = est_st1 ? (c2[b2].pos + 1100) : (c2[b2].pos + 200);
            int32_t rp = 0; int rsc = 0; uint8_t rug = 0;
            mate_rescue_gpu(raw1, rlen, est_st1, ref_flat + contig_offs[tid], (int32_t)contig_lens[tid], w0, w1, rp, rsc, rug);
            if (rsc >= 40 && s2_best + rsc > best_p_sc) {
                rescued = true; resc_tid = tid;
                resc_pos1 = rp; resc_sc1 = rsc; resc_st1 = est_st1; resc_ug1 = rug;
                resc_pos2 = c2[b2].pos; resc_sc2 = s2_best; resc_st2 = (uint8_t)c2[b2].strand; resc_ug2 = ug2[b2];
                if (best_p_sc > sub_p_sc) sub_p_sc = best_p_sc;
                best_p_sc = s2_best + rsc;
                int32_t fp = resc_st1 ? resc_pos2 : resc_pos1, rrp = resc_st1 ? resc_pos1 : resc_pos2;
                best_tlen = (rrp + rlen) - fp;
                if (b2_sub >= 0 && s2_sub >= s2_best - 25) {
                    uint32_t stid = c2[b2_sub].tid; uint8_t sest = c2[b2_sub].strand ^ 1;
                    int32_t sw0 = sest ? (c2[b2_sub].pos - 50) : (c2[b2_sub].pos - 1000);
                    int32_t sw1 = sest ? (c2[b2_sub].pos + 1100) : (c2[b2_sub].pos + 200);
                    int32_t srp = 0; int srsc = 0; uint8_t srug = 0;
                    mate_rescue_gpu(raw1, rlen, sest, ref_flat + contig_offs[stid], (int32_t)contig_lens[stid], sw0, sw1, srp, srsc, srug);
                    if (srsc >= 40) {
                        int sps = s2_sub + srsc;
                        if (sps > best_p_sc) {
                            sub_p_sc = max(sub_p_sc, best_p_sc);
                            best_p_sc = sps; resc_tid = stid;
                            resc_pos1 = srp; resc_sc1 = srsc; resc_st1 = sest; resc_ug1 = srug;
                            resc_pos2 = c2[b2_sub].pos; resc_sc2 = s2_sub; resc_st2 = (uint8_t)c2[b2_sub].strand; resc_ug2 = ug2[b2_sub];
                            int32_t fp2 = resc_st1 ? resc_pos2 : resc_pos1, rrp2 = resc_st1 ? resc_pos1 : resc_pos2;
                            best_tlen = (rrp2 + rlen) - fp2;
                        } else if (sps > sub_p_sc) {
                            sub_p_sc = sps;
                        }
                    }
                }
            }
        }

        int unpaired_best = s1_best + s2_best - UNPAIRED_PEN;
        if (best_p_sc >= 60 && best_p_sc >= unpaired_best) {
            po.proper = 1;
            if (rescued) {
                po.tid1 = resc_tid; po.tid2 = resc_tid; po.pos1 = resc_pos1; po.pos2 = resc_pos2;
                po.sc1 = (int16_t)resc_sc1; po.sc2 = (int16_t)resc_sc2; po.strand1 = resc_st1; po.strand2 = resc_st2;
                po.ungapped1 = resc_ug1; po.ungapped2 = resc_ug2;
            } else {
                po.tid1 = c1[pi_best].tid; po.tid2 = c2[pj_best].tid; po.pos1 = c1[pi_best].pos; po.pos2 = c2[pj_best].pos;
                po.sc1 = (int16_t)sc1[pi_best]; po.sc2 = (int16_t)sc2[pj_best]; po.strand1 = (uint8_t)c1[pi_best].strand; po.strand2 = (uint8_t)c2[pj_best].strand;
                po.ungapped1 = ug1[pi_best]; po.ungapped2 = ug2[pj_best];
            }
            po.tlen = best_tlen;
            int p_sub = max(sub_p_sc, max(38, unpaired_best));
            if (!rescued && pi_best == b1 && pj_best == b2) p_sub = max(sub_p_sc, 38);
            else if (rescued && ((b1 >= 0 && resc_tid == c1[b1].tid && abs(resc_pos1 - c1[b1].pos) <= 50) ||
                                 (b2 >= 0 && resc_tid == c2[b2].tid && abs(resc_pos2 - c2[b2].pos) <= 50))) p_sub = max(sub_p_sc, 38);
            calc_pe_mapq(
                best_p_sc, p_sub, sub_p_sc, n_p_sub,
                po.sc1, s1_sub, n1_sub, rep1[pid], mocc1[pid],
                po.sc2, s2_sub, n2_sub, rep2[pid], mocc2[pid],
                rlen, po.mq1, po.mq2
            );
        } else {
            po.proper = 0;
            if (b1 >= 0 && s1_best >= 30) {
                po.tid1 = c1[b1].tid; po.pos1 = c1[b1].pos; po.sc1 = (int16_t)s1_best;
                po.strand1 = (uint8_t)c1[b1].strand; po.ungapped1 = ug1[b1];
                po.mq1 = calc_se_mapq(s1_best, s1_sub, n1_sub, rep1[pid], mocc1[pid], rlen);
            }
            if (b2 >= 0 && s2_best >= 30) {
                po.tid2 = c2[b2].tid; po.pos2 = c2[b2].pos; po.sc2 = (int16_t)s2_best;
                po.strand2 = (uint8_t)c2[b2].strand; po.ungapped2 = ug2[b2];
                po.mq2 = calc_se_mapq(s2_best, s2_sub, n2_sub, rep2[pid], mocc2[pid], rlen);
            }
        }
        out[pid] = po;
    }
}

__global__ void dv_zero_u32_kernel(uint32_t* p) {
    *p = 0;
}

} // namespace

extern "C" int bmb_dv_minalign_batch(
    bmb_stream stream, const bmb_dv_index* idx,
    const uint8_t* r1_2b, const uint8_t* r2_2b, uint32_t n_pairs,
    const bmb_dv_align_scratch* scratch, bmb_dv_pair_out* out,
    float* out_ms
) {
    if (n_pairs == 0) {
        if (out_ms) *out_ms = 0.0f;
        return 0;
    }
    if (!idx || !r1_2b || !r2_2b || !scratch || !out) return (int)cudaErrorInvalidValue;
    if (n_pairs > scratch->cap_pairs) return (int)cudaErrorInvalidValue;
    if (idx->read_len < (uint32_t)DV_K || idx->read_len > (uint32_t)DV_MAX_RLEN) return (int)cudaErrorInvalidValue;
    if (idx->ht_bits == 0 || idx->ht_bits > 34) return (int)cudaErrorInvalidValue;

    cudaStream_t st = static_cast<cudaStream_t>(stream);
    uint64_t ht_mask = (1ULL << idx->ht_bits) - 1ULL;
    int rlen = (int)idx->read_len;
    int blocks = (int)((n_pairs + 255U) / 256U);
    int slow_blocks = (int)min((uint32_t)max(64, blocks / 2), 4096U);

    static int prof_enabled = -1;
    if (prof_enabled < 0) prof_enabled = (getenv("BMB_DV_PROFILE") != nullptr) ? 1 : 0;

    cudaEvent_t ev0 = nullptr, ev1 = nullptr;
    cudaEvent_t pe[7] = {};
    if (prof_enabled) {
        for (int i = 0; i < 7; ++i) cudaEventCreate(&pe[i]);
        cudaEventRecord(pe[0], st);
    }
    if (out_ms) {
        cudaError_t e = cudaEventCreate(&ev0);
        if (e != cudaSuccess) return (int)e;
        e = cudaEventCreate(&ev1);
        if (e != cudaSuccess) { cudaEventDestroy(ev0); return (int)e; }
        cudaEventRecord(ev0, st);
    }

    // R1: Stage 1a (pure-register unique fast path) -> Stage 1b (warp-cooperative __shared__ LTAB=128)
    dv_zero_u32_kernel<<<1, 1, 0, st>>>(scratch->slow_cnt);
    dv_seed_unique_kernel<<<blocks, 256, 0, st>>>(
        r1_2b, n_pairs, rlen, idx->ht, ht_mask, idx->max_occ,
        scratch->top1, scratch->rep1, scratch->mocc1, scratch->slow_idx, scratch->slow_cnt
    );
    if (prof_enabled) cudaEventRecord(pe[1], st);
    dv_seed_repeat_kernel<<<slow_blocks, 256, 0, st>>>(
        r1_2b, rlen, idx->ht, ht_mask, idx->postings, idx->max_occ,
        scratch->slow_idx, scratch->slow_cnt, scratch->top1, scratch->rep1, scratch->mocc1
    );
    if (prof_enabled) cudaEventRecord(pe[2], st);

    uint32_t r1_slow = 0, r2_slow = 0, pair_slow = 0;
    if (prof_enabled) { cudaStreamSynchronize(st); r1_slow = *scratch->slow_cnt; }

    // R2: Stage 1a -> Stage 1b
    dv_zero_u32_kernel<<<1, 1, 0, st>>>(scratch->slow_cnt);
    dv_seed_unique_kernel<<<blocks, 256, 0, st>>>(
        r2_2b, n_pairs, rlen, idx->ht, ht_mask, idx->max_occ,
        scratch->top2, scratch->rep2, scratch->mocc2, scratch->slow_idx, scratch->slow_cnt
    );
    if (prof_enabled) cudaEventRecord(pe[3], st);
    dv_seed_repeat_kernel<<<slow_blocks, 256, 0, st>>>(
        r2_2b, rlen, idx->ht, ht_mask, idx->postings, idx->max_occ,
        scratch->slow_idx, scratch->slow_cnt, scratch->top2, scratch->rep2, scratch->mocc2
    );
    if (prof_enabled) { cudaEventRecord(pe[4], st); cudaStreamSynchronize(st); r2_slow = *scratch->slow_cnt; }

    // Stage 2a + 2b: Fast-path pair scoring -> compacted mate rescue (reuses slow_idx/slow_cnt)
    dv_zero_u32_kernel<<<1, 1, 0, st>>>(scratch->slow_cnt);
    dv_score_and_pair_fast_kernel<<<blocks, 256, 0, st>>>(
        r1_2b, r2_2b, scratch->top1, scratch->top2,
        scratch->rep1, scratch->rep2, scratch->mocc1, scratch->mocc2,
        n_pairs, rlen, idx->ref_flat, idx->contig_offs, idx->contig_lens,
        scratch->slow_idx, scratch->slow_cnt, out
    );
    if (prof_enabled) cudaEventRecord(pe[5], st);
    dv_score_and_pair_rescue_kernel<<<slow_blocks, 128, 0, st>>>(
        r1_2b, r2_2b, scratch->top1, scratch->top2,
        scratch->rep1, scratch->rep2, scratch->mocc1, scratch->mocc2,
        scratch->slow_idx, scratch->slow_cnt, rlen, idx->ref_flat,
        idx->contig_offs, idx->contig_lens, out
    );
    if (prof_enabled) cudaEventRecord(pe[6], st);

    if (out_ms) cudaEventRecord(ev1, st);
    cudaError_t launch_err = cudaGetLastError();
    cudaError_t err = cudaStreamSynchronize(st);
    if (launch_err != cudaSuccess && err == cudaSuccess) err = launch_err;
    if (prof_enabled) {
        pair_slow = *scratch->slow_cnt;
        float t[6] = {};
        for (int i = 0; i < 6; ++i) cudaEventElapsedTime(&t[i], pe[i], pe[i + 1]);
        fprintf(stderr,
            "[dv-gpu-prof] n=%u | r1_u=%.1fms r1_rep=%.1fms(%u) | r2_u=%.1fms r2_rep=%.1fms(%u) | pair_fast=%.1fms pair_resc=%.1fms(%u) | sum=%.1fms\n",
            n_pairs, t[0], t[1], r1_slow, t[2], t[3], r2_slow, t[4], t[5], pair_slow,
            t[0]+t[1]+t[2]+t[3]+t[4]+t[5]);
        for (int i = 0; i < 7; ++i) cudaEventDestroy(pe[i]);
    }
    if (out_ms) {
        if (err == cudaSuccess) cudaEventElapsedTime(out_ms, ev0, ev1);
        cudaEventDestroy(ev0);
        cudaEventDestroy(ev1);
    }
    return (int)err;
}
