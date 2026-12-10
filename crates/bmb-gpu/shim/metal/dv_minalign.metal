// Metal 3.1 clean-room port of `shim/dv_minalign.cu` for `bmb run --caller deepvariant`.
//
// Operates directly on zero-copy `MTLResourceStorageModeShared` buffers wrapping
// 2 MiB-aligned `HostBuf` memory on Apple Silicon unified memory:
// - Stage 1a (`dv_seed_unique_kernel`): register-only fast path for unique reads.
// - Stage 1b (`dv_seed_repeat_kernel`): simdgroup-cooperative threadgroup SRAM
//   256-slot open-addressed table with deterministic lane-0 sequential admission
//   tracking `min(diag)` per admitting rarest minimizer (`s_first_oi`).
// - Stage 2a (`dv_score_and_pair_fast_kernel`): ungapped fast path + banded +/-16
//   BWA-MEM SW + paired-end scoring & MAPQ calibration.
// - Stage 2b (`dv_score_and_pair_rescue_kernel`): compacted insert-size-bounded 11-mer mate
//   rescue with runner-up verification.
#include <metal_stdlib>
using namespace metal;

constant int DV_K = 21;
constant int DV_W = 11;
constant ulong DV_KMASK = (1UL << (2 * DV_K)) - 1UL;
constant int DV_TOPK = 16;
constant int DV_MAX_MIN = 40;
constant ulong DV_U64_MAX = 0xFFFFFFFFFFFFFFFFUL;

struct DvSlot {
    ulong key_occ;
    ulong val;
};

struct DvLocus {
    uint tid;
    int pos;
    ushort score;
    ushort strand;
    uint pad;
};

struct DvPairOut {
    uint tid1;
    uint tid2;
    int pos1;
    int pos2;
    short sc1;
    short sc2;
    int tlen;
    uchar mq1;
    uchar mq2;
    uchar strand1;
    uchar strand2;
    uchar ungapped1;
    uchar ungapped2;
    uchar proper;
    uchar pad;
};

struct DvSeedParams {
    ulong ht_mask;
    uint n_reads;
    int rlen;
    uint max_occ;
    uint pad;
};

struct DvPairParams {
    uint n_pairs;
    int rlen;
    int pestat_low, pestat_high, mate_ceiling;
};

static inline ulong dv_hash64(ulong key) {
    key = (~key + (key << 21)) & DV_KMASK;
    key = key ^ (key >> 24);
    key = ((key + (key << 3)) + (key << 8)) & DV_KMASK;
    key = key ^ (key >> 14);
    key = ((key + (key << 2)) + (key << 4)) & DV_KMASK;
    key = key ^ (key >> 28);
    key = (key + (key << 31)) & DV_KMASK;
    return key;
}

static inline ulong dv_mix64(ulong x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdUL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53UL;
    x ^= x >> 33;
    return x;
}


kernel void dv_zero_u32_kernel(device uint* p [[buffer(0)]]) {
    *p = 0u;
}

kernel void dv_seed_unique_kernel(
    device const uchar* reads2b [[buffer(0)]],
    device const DvSlot* ht [[buffer(1)]],
    device DvLocus* out_top [[buffer(2)]],
    device uchar* out_rep_frac [[buffer(3)]],
    device uchar* out_min_occ [[buffer(4)]],
    device uint* slow_idx [[buffer(5)]],
    device atomic_uint* slow_cnt [[buffer(6)]],
    constant DvSeedParams& P [[buffer(7)]],
    uint rid [[thread_position_in_grid]]
) {
    if (rid >= P.n_reads) return;
    int rlen = P.rlen;
    ulong ht_mask = P.ht_mask;
    uint max_occ = P.max_occ;
    device const uchar* seq = reads2b + (ulong)rid * (ulong)rlen;

    ulong uk[4];
    int up[4];
    uchar uc[4], um[4];
    ushort u_minq[4], u_maxq[4];
    int nu = 0, n_u = 0, n_valid = 0, n_rep = 0, n_min = 0;
    bool overflow_u = false;

    ulong fwd = 0, rev = 0;
    int valid = 0;
    ulong buf_h[DV_W], buf_k[DV_W];
    ushort buf_p[DV_W];
    uchar buf_s[DV_W];
    int bpos = 0, bcnt = 0, midx = -1;
    ulong mh = DV_U64_MAX;
    ushort last_p = 0xFFFF;

    for (int i = 0; i < rlen; ++i) {
        uchar b = seq[i];
        if (b >= 4) {
            valid = 0; bcnt = 0; midx = -1; mh = DV_U64_MAX;
            continue;
        }
        fwd = ((fwd << 2) | (ulong)b) & DV_KMASK;
        rev = (rev >> 2) | ((ulong)(3 - b) << (2 * (DV_K - 1)));
        if (++valid < DV_K) continue;
        if (fwd == rev) continue;
        uchar st = (fwd < rev) ? 0 : 1;
        ulong can = st ? rev : fwd;
        ulong h = dv_hash64(can);
        ushort qpos = (ushort)(i + 1 - DV_K);
        buf_h[bpos] = h; buf_k[bpos] = can; buf_p[bpos] = qpos; buf_s[bpos] = st;
        if (bcnt < DV_W) bcnt++;
        if (bcnt == DV_W) {
            if (midx == bpos || midx < 0) {
                mh = DV_U64_MAX;
                for (int j = 0; j < DV_W; ++j) {
                    if (buf_h[j] < mh) { mh = buf_h[j]; midx = j; }
                }
            } else if (h < mh) {
                mh = h; midx = bpos;
            }
            if (buf_p[midx] != last_p && n_min < DV_MAX_MIN) {
                ulong k = buf_k[midx];
                ushort mq = buf_p[midx];
                uchar ms = buf_s[midx];
                last_p = mq;
                n_min++;

                ulong target = k + 1UL;
                ulong slot_idx = dv_mix64(k) & ht_mask;
                ulong ko = 0, val = 0;
                for (int probe = 0; probe < 1024; ++probe) {
                    device const DvSlot* sp = ht + ((slot_idx + (ulong)probe) & ht_mask);
                    ulong sko = sp->key_occ;
                    ulong sk = sko >> 22;
                    if (sk == 0) break;
                    if (sk == target) { ko = sko; val = sp->val; break; }
                }
                uint occ = (uint)(ko & 0x3FFFFFUL);
                if (occ > max_occ) {
                    n_rep++;
                } else if (occ > 0) {
                    n_valid++;
                    if (occ == 1) {
                        n_u++;
                        uint tid = (uint)(val >> 33);
                        int rpos = (int)((val >> 1) & 0xFFFFFFFFUL);
                        uint rst = (uint)(val & 1UL);
                        uint is_rev = (rst ^ (uint)ms);
                        int diag = is_rev ? (rpos - (rlen - DV_K - (int)mq)) : (rpos - (int)mq);
                        if (diag < 0) diag = 0;
                        ulong bk = ((ulong)tid << 25) | ((ulong)is_rev << 24) | ((ulong)(diag >> 7) & 0xFFFFFFUL);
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
            DvLocus top[DV_TOPK];
            for (int t = 0; t < DV_TOPK; ++t) top[t] = {0xFFFFFFFFu, 0, 0, 0, 0};
            for (int i = 0; i < nu; ++i) {
                DvLocus cand = {(uint)(uk[i] >> 25), up[i], (ushort)uc[i], (ushort)((uk[i] >> 24) & 1UL), (uint)uc[i]};
                int p = DV_TOPK - 1;
                if (cand.score <= top[p].score) continue;
                while (p > 0 && cand.score > top[p - 1].score) { top[p] = top[p - 1]; p--; }
                top[p] = cand;
            }
            for (int t = 0; t < DV_TOPK; ++t) out_top[(ulong)rid * (ulong)DV_TOPK + (ulong)t] = top[t];
            out_rep_frac[rid] = 0;
            out_min_occ[rid] = 1;
            return;
        }
    }

    uint pos = atomic_fetch_add_explicit(slow_cnt, 1u, memory_order_relaxed);
    slow_idx[pos] = rid;
}

static inline ulong locus_hash(DvLocus a, ulong rhash) {
    ulong x = ((ulong)a.tid << 33) | ((ulong)(uint)a.pos << 1) | (ulong)a.strand;
    return dv_mix64(x ^ rhash);
}

static inline bool locus_better(DvLocus a, DvLocus b, ulong rhash) {
    if (a.score != b.score) return a.score > b.score;
    if (a.pad != b.pad) return a.pad > b.pad;
    ulong ha = locus_hash(a, rhash), hb = locus_hash(b, rhash);
    if (ha != hb) return ha < hb;
    if (a.tid != b.tid) return a.tid < b.tid;
    if (a.pos != b.pos) return a.pos < b.pos;
    return a.strand < b.strand;
}

static inline uchar oriented_base(device const uchar* raw, int rlen, int i, uchar is_rev) {
    if (!is_rev) return raw[i];
    uchar b = raw[rlen - 1 - i];
    return (b < 4) ? (uchar)(3 - b) : 4;
}

#include "../dv_k51.h"

template<bool K51>
kernel void dv_seed_cooperative(
    device const uchar* reads2b [[buffer(0)]],
    device const DvSlot* ht [[buffer(1)]],
    device const ulong* postings [[buffer(2)]],
    device const uint* slow_idx [[buffer(3)]],
    device const uint* slow_cnt [[buffer(4)]],
    device DvLocus* out_top [[buffer(5)]],
    device uchar* out_rep_frac [[buffer(6)]],
    device uchar* out_min_occ [[buffer(7)]],
    constant DvSeedParams& P [[buffer(8)]],
    device uint* k51_idx [[buffer(9)]],
    device atomic_uint* k51_cnt [[buffer(10)]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint num_tgs [[threadgroups_per_grid]],
    uint tid_in_tg [[thread_index_in_threadgroup]]
) {
    // 2 simdgroups (64 threads) per threadgroup -> ~13 KiB threadgroup SRAM with LTAB=256.
    constexpr int WARPS_PER_BLK = 2;
    constexpr int LTAB = 256;

    threadgroup uint64_t seed_keys[WARPS_PER_BLK][K51 ? 1 : 160];
    threadgroup SeedTable tables[WARPS_PER_BLK];
    threadgroup ulong  s_kmer[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup ulong  s_val[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup uint   s_occ[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup ushort s_qpos[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup uchar  s_strand[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup uchar  s_ord[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup int    s_meta[WARPS_PER_BLK][4];

    const int w = (int)(tid_in_tg >> 5);
    const int lane = (int)(tid_in_tg & 31u);
    threadgroup SeedTable& table = tables[w];
    const uint warp_global = tg_id * (uint)WARPS_PER_BLK + (uint)w;
    const uint total_warps = num_tgs * (uint)WARPS_PER_BLK;
    const uint n_slow = *slow_cnt;
    const int rlen = P.rlen;
    const ulong ht_mask = P.ht_mask;
    const uint max_occ = P.max_occ;

    for (uint si = warp_global; si < n_slow; si += total_warps) {
        uint rid = slow_idx[si];
        device const uchar* seq = reads2b + (ulong)rid * (ulong)rlen;

        // Reuse LTAB storage before the first insertion.
        int extracted = extract_cooperative<K51>(seq, rlen, lane, table.keys, seed_keys[w],
            table.first_seed, table.positions, s_kmer[w], s_qpos[w], s_strand[w]);
        simdgroup_barrier(mem_flags::mem_threadgroup);
        for (int i = lane; i < LTAB; i += 32) {
            table.keys[i] = DV_U64_MAX;
        }
        if (lane == 0) {
            s_meta[w][0] = extracted;
            table.used = 0u;
            table.strong = 0u;
            table.overflow = 0u;
        }
        simdgroup_barrier(mem_flags::mem_threadgroup);

        int n_min = s_meta[w][0];
        for (int m = lane; m < n_min; m += 32) {
            ulong k = s_kmer[w][m], target = K51 ? ((k >> 22) ? (k >> 22) : 1) : k + 1;
            ulong slot_idx = dv_mix64(k) & ht_mask;
            ulong ko = 0, val = 0;
            for (int probe = 0; probe < 1024; ++probe) {
                device const DvSlot* sp = ht + ((slot_idx + (ulong)probe) & ht_mask);
                ulong sko = sp->key_occ;
                ulong sk = sko >> 22;
                if (sk == 0) break;
                if (sk == target) { ko = sko; val = sp->val; break; }
            }
            s_occ[w][m] = (uint)(ko & 0x3FFFFFUL);
            s_val[w][m] = val;
        }
        simdgroup_barrier(mem_flags::mem_threadgroup);

        if (lane == 0) {
            int n_valid = 0, n_rep = 0, n_single = 0;
            for (int m = 0; m < n_min; ++m) {
                uint occ = s_occ[w][m];
                if (occ > max_occ) { n_rep++; continue; }
                if (occ == 0) continue;
                n_single += occ == 1;
                int ins = n_valid++;
                while (ins > 0 && occ < s_occ[w][s_ord[w][ins - 1]]) {
                    s_ord[w][ins] = s_ord[w][ins - 1];
                    ins--;
                }
                s_ord[w][ins] = (uchar)m;
            }
            s_meta[w][1] = n_valid;
            s_meta[w][2] = n_rep;
            s_meta[w][3] = n_single;
        }
        simdgroup_barrier(mem_flags::mem_threadgroup);

        int n_valid = s_meta[w][1];
        int n_rep = s_meta[w][2];
        ulong rhash = dv_mix64((n_min > 0 ? s_kmer[w][0] : 0UL) ^ ((ulong)rid * 0x9E3779B97F4A7C15UL));

        for (int oi = 0; oi < n_valid; ++oi) {
            int m = (int)s_ord[w][oi];
            uint occ = s_occ[w][m];
            if (oi >= 16 && table.strong && occ > 256u) break;
            // Singleton postings are inline. One lane per minimizer prepares a
            // contiguous batch while preserving the original seed order.
            int singles = occ == 1 ? min(32, s_meta[w][3] - oi) : 0;
            if (lane < singles) m = s_ord[w][oi + lane];
            ulong val = s_val[w][m];
            uint qpos = (uint)s_qpos[w][m], qst = (uint)s_strand[w][m];
            uint j_off = (occ > 32u) ? (uint)((rhash ^ ((ulong)oi * 0xBF58476D1CE4E5B9UL)) % occ) : 0u;

            for (uint base = 0; base < (singles ? uint32_t(singles) : occ); base += 32u) {
                uint j = base + (uint)lane;
                bool active = singles ? lane < singles : j < occ;
                uint64_t bk = 0;
                int diag = 0;
                if (active) {
                    uint idx = j + j_off;
                    if (idx >= occ) idx -= occ;
                    ulong hit = (occ == 1u) ? val : postings[val + (ulong)idx];
                    uint tid = (uint)(hit >> 33);
                    int rpos = (int)((hit >> 1) & 0xFFFFFFFFUL);
                    uint rst = (uint)(hit & 1UL), is_rev = (rst ^ qst);
                    diag = is_rev ? (rpos - (rlen - (K51 ? DV_K2 : DV_K) - (int)qpos)) : (rpos - (int)qpos);
                    if (diag < 0) diag = 0;
                    bk = ((ulong)tid << 25) | ((ulong)is_rev << 24) | ((ulong)(diag >> 7) & 0xFFFFFFUL);
                }
                admit_seed_wave(table, lane, active, bk, diag, oi, singles != 0);
            }
            if (singles) oi += singles - 1;
        }

        if (lane == 0) {
            DvLocus top[DV_TOPK];
            for (int t = 0; t < DV_TOPK; ++t) {
                top[t] = {0xFFFFFFFFu, 0, 0, 0, 0};
            }
            for (uint32_t used = 0; used < table.used; ++used) {
                int sl = table.occupied[used];
                ulong bk = table.keys[sl];
                ushort c = (ushort)min(250u, uint32_t(table.counts[sl]));
                uint cu = table.unique_counts[sl];
                DvLocus cand = {(uint)(bk >> 25), table.positions[sl], c, (ushort)((bk >> 24) & 1UL), cu};
                if (!locus_better(cand, top[DV_TOPK - 1], rhash)) continue;
                int p = DV_TOPK - 1;
                while (p > 0 && locus_better(cand, top[p - 1], rhash)) {
                    top[p] = top[p - 1];
                    p--;
                }
                top[p] = cand;
            }
            uint8_t rarest = n_valid ? uint8_t(min(255u, s_occ[w][s_ord[w][0]])) : 255;
            if (finish_repeat_seeds<K51>(top, out_top + uint64_t(rid) * DV_TOPK,
                    out_rep_frac + rid, out_min_occ + rid, n_min, n_valid, n_rep,
                    rarest, table.overflow != 0)) {
                k51_idx[atomic_fetch_add_explicit(k51_cnt, 1u, memory_order_relaxed)] = rid;
            }
        }
        simdgroup_barrier(mem_flags::mem_threadgroup);
    }
}

template [[host_name("dv_seed_repeat_kernel")]] kernel void dv_seed_cooperative<false>(
    device const uchar*, device const DvSlot*, device const ulong*, device const uint*, device const uint*, device DvLocus*, device uchar*, device uchar*,
    constant DvSeedParams&, device uint*, device atomic_uint*, uint, uint, uint);

template [[host_name("dv_seed_k51_kernel")]] kernel void dv_seed_cooperative<true>(
    device const uchar*, device const DvSlot*, device const ulong*, device const uint*, device const uint*, device DvLocus*, device uchar*, device uchar*,
    constant DvSeedParams&, device uint*, device atomic_uint*, uint, uint, uint);

static inline int ungapped_score(
    device const uint8_t* raw, int rlen, uint8_t is_rev,
    device const uint8_t* ref, int clen, int pos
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

static inline int pair_span(int fwd, int rev, int rlen, int low, int high) {
    long span = (long)rev - fwd + rlen;
    return span >= low && span <= high ? (int)span : -1;
}

static inline int pair_score(int sum, int span, device const short* isz_pen) {
    return max(0, sum - (int)isz_pen[min(span, 4095)]);
}

static void mate_rescue_gpu(
    device const uchar* raw_mate, int rlen, uchar is_rev,
    device const uchar* ref_contig, int clen,
    thread const RescueSeeds& seeds, int lane,
    int anchor_pos, int anchor_sc, int pestat_low, int pestat_high, device const short* isz_pen,
    thread int& out_pos, thread int& out_sc, thread uchar& out_ungapped, thread int& out_sec_sc
) {
    out_sc = 0; out_pos = 0; out_ungapped = 0; out_sec_sc = 0;
    long pos = anchor_pos;
    long w0 = is_rev ? pos + pestat_low - rlen - 32 : pos + rlen - pestat_high - 32;
    long w1 = is_rev ? pos + pestat_high + 32 : pos + rlen - pestat_low + 32;
    int win_start = (int)min((long)clen, max((long)0, w0));
    int win_end = (int)min((long)clen, max((long)0, w1));
    // Only the 11-mer search is windowed; SW scores against the full contig.
    if (win_end - win_start < 11) return;
    int nk = seeds.count;
    if (nk == 0) return;
    uint64_t low = seeds.low, high = seeds.high, middle = seeds.middle;
    int cand_pos[8]; int cand_hits[8] = {0, 0, 0, 0, 0, 0, 0, 0}; int nc = 0;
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
                int est = max(0, rpos - seeds.offsets[t]);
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
    int csc[8]; uchar cug[8];
    int best_c = -1, sec_c = -1;
    for (int c = 0; c < nc; ++c) {
        uchar ug = 0;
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

static inline uchar effective_rep_frac(
    uchar raw_rep_byte, device const DvLocus* c, int n, int win_idx,
    thread uint& out_uwin, thread bool& out_trunc
) {
    uchar raw_rep = raw_rep_byte & 0x7Fu;
    bool ovf = (raw_rep_byte & 0x80u) != 0u;
    out_trunc = ovf;
    out_uwin = 0u;
    if (win_idx < 0 || win_idx >= n) return raw_rep;
    uint u_win = c[win_idx].pad;
    out_uwin = u_win;
    uint u_sec = 0u;
    for (int i = 0; i < n; ++i) {
        if (i == win_idx) continue;
        if (c[i].tid != c[win_idx].tid || c[i].strand != c[win_idx].strand || abs(c[i].pos - c[win_idx].pos) > 50) {
            if (c[i].pad > u_sec) u_sec = c[i].pad;
        }
    }
    if (u_win >= 3u && u_sec <= 1u) { out_trunc = false; return 0; }
    if (u_win >= 2u && u_win >= u_sec + 2u) { out_trunc = false; return (uchar)(raw_rep / 3u); }
    return raw_rep;
}

static inline uchar calc_se_mapq(
    int s1, int s2, int n_sub, uchar rep_frac, uchar min_occ, int rlen,
    uint u_win, bool truncated
) {
    if (s1 < 30) return 0;
    int sub = max(s2, 19);
    if (sub >= s1) return 0;
    if (min_occ > DV_TOPK && rep_frac >= 50 && s2 == 0) return 0;
    float id_bwa = fmax(0.0f, 1.0f - (float)(rlen - s1) / (5.0f * (float)rlen));
    float id_len = fmax(0.0f, (float)s1 / (float)rlen);
    float ident  = fmin(id_bwa, id_len);
    float coef   = (rlen > 50) ? (3.912023f / log((float)rlen)) : 1.0f;
    float tmp    = coef * ident * ident;
    float q      = 6.02f * (float)(s1 - sub) * tmp * tmp;
    if (n_sub > 0) q -= 4.343f * log((float)(n_sub + 1));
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
    return (uchar)(q + 0.499f);
}

static inline void calc_pe_mapq(
    int best_p_sc, int p_sub, int sub_p_sc, int n_p_sub,
    int sc1, int s1_sub, int n1_sub, uchar rep1, uchar mocc1, uint u1, bool tr1,
    int sc2, int s2_sub, int n2_sub, uchar rep2, uchar mocc2, uint u2, bool tr2,
    int rlen, thread uchar& out_mq1, thread uchar& out_mq2
) {
    int qp = (int)(6.02f * (float)max(0, best_p_sc - p_sub) + 0.499f);
    if (n_p_sub > 0) qp -= (int)(4.343f * log((float)(n_p_sub + 1)) + 0.499f);
    qp = min(60, max(0, qp));

    uchar q1_se = calc_se_mapq(sc1, s1_sub, n1_sub, rep1, mocc1, rlen, u1, tr1);
    uchar q2_se = calc_se_mapq(sc2, s2_sub, n2_sub, rep2, mocc2, rlen, u2, tr2);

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

    out_mq1 = (uchar)min(60, max((int)q1_se, min(q_pair, (int)q1_se + 40)));
    out_mq2 = (uchar)min(60, max((int)q2_se, min(q_pair, (int)q2_se + 40)));
}

static inline ulong pair_tie_hash(uint pid, uint tid, int pos1, int pos2) {
    ulong x = ((ulong)pid * 0x9E3779B97F4A7C15UL)
            ^ ((ulong)tid << 40)
            ^ ((ulong)(uint)pos1 << 17)
            ^ (ulong)(uint)pos2;
    return dv_mix64(x);
}

struct RescueBestState {
    uint win_tid;
    int win_pos1, win_pos2;
    int win_sc1, win_sc2;
    uchar win_st1, win_st2, win_ug1, win_ug2;
    int win_i1, win_i2;
    bool tied1, tied2;
    int best_p_sc, sub_p_sc, n_p_sub, best_tlen;
    ulong best_hash;
};

static inline void consider_rescued_pair(
    thread RescueBestState& st, int rlen,
    uint tid,
    int p1, int s1, uchar st1, uchar u1, int i1,
    int p2, int s2, uchar st2, uchar u2, int i2,
    int second_pair_sc, unsigned pid, int pestat_low, int pestat_high, device const short* isz_pen
) {
    int fp = st1 ? p2 : p1, rrp = st1 ? p1 : p2;
    int isz = pair_span(fp, rrp, rlen, pestat_low, pestat_high);
    if (isz < 0) return;
    int ps = pair_score(s1 + s2, isz, isz_pen);
    bool distinct = (st.win_tid == 0xFFFFFFFFu)
        || (tid != st.win_tid || st1 != st.win_st1 || st2 != st.win_st2
            || abs(p1 - st.win_pos1) > 50 || abs(p2 - st.win_pos2) > 50);
    ulong hash = pair_tie_hash(pid, tid, p1, p2);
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

kernel void dv_pair_unique_kernel(
    device const uchar* r1_2b [[buffer(0)]],
    device const uchar* r2_2b [[buffer(1)]],
    device const DvLocus* top1 [[buffer(2)]],
    device const DvLocus* top2 [[buffer(3)]],
    device const uchar* rep1 [[buffer(4)]],
    device const uchar* rep2 [[buffer(5)]],
    device const uchar* mocc1 [[buffer(6)]],
    device const uchar* mocc2 [[buffer(7)]],
    device const uchar* ref_flat [[buffer(8)]],
    device const ulong* contig_offs [[buffer(9)]],
    device const uint* contig_lens [[buffer(10)]],
    device uint* mid_idx [[buffer(11)]],
    device atomic_uint* mid_cnt [[buffer(12)]],
    device DvPairOut* out [[buffer(13)]],
    constant DvPairParams& P [[buffer(14)]],
    device const short* isz_pen [[buffer(15)]],
    uint pid [[thread_position_in_grid]]
) {
    if (pid >= P.n_pairs) return;
    int rlen = P.rlen;
    int pestat_low = P.pestat_low, pestat_high = P.pestat_high;
    device const uchar* raw1 = r1_2b + (ulong)pid * (ulong)rlen;
    device const uchar* raw2 = r2_2b + (ulong)pid * (ulong)rlen;
    device const DvLocus* c1 = top1 + (ulong)pid * (ulong)DV_TOPK;
    device const DvLocus* c2 = top2 + (ulong)pid * (ulong)DV_TOPK;

    if (c1[0].tid != 0xFFFFFFFFu && c1[0].tid == c2[0].tid && c1[0].strand != c2[0].strand
        && c1[1].tid == 0xFFFFFFFFu && c2[1].tid == 0xFFFFFFFFu) {
        int span = pair_span(c1[0].strand ? c2[0].pos : c1[0].pos,
                             c1[0].strand ? c1[0].pos : c2[0].pos, rlen, pestat_low, pestat_high);
        if (span >= 0) {
            device const uint8_t* ref = ref_flat + contig_offs[c1[0].tid];
            int clen = (int)contig_lens[c1[0].tid];
            int sc1 = ungapped_score(raw1, rlen, c1[0].strand, ref, clen, c1[0].pos);
            int sc2 = ungapped_score(raw2, rlen, c2[0].strand, ref, clen, c2[0].pos);
            int ps = pair_score(sc1 + sc2, span, isz_pen);
            int unpaired = sc1 + sc2 - 17;
            if (sc1 >= max(30, rlen - 22) && sc2 >= max(30, rlen - 22)
                && ps >= 200 && ps >= unpaired) {
                DvPairOut po = {};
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
    uint32_t slot = atomic_fetch_add_explicit(mid_cnt, 1u, memory_order_relaxed);
    mid_idx[slot] = pid;
}

// Pack the candidates requiring SW together within each threadgroup.
// Scores are indexed by mid-queue slot through pairing and rescue.
kernel void dv_score_mid_kernel(
    device const uchar* r1_2b [[buffer(0)]], device const uchar* r2_2b [[buffer(1)]],
    device const DvLocus* top1 [[buffer(2)]], device const DvLocus* top2 [[buffer(3)]],
    device const uchar* ref_flat [[buffer(8)]], device const ulong* contig_offs [[buffer(9)]],
    device const uint* contig_lens [[buffer(10)]], constant DvPairParams& P [[buffer(14)]],
    device ushort* rescue_scores [[buffer(16)]], device const uint* mid_idx [[buffer(17)]],
    device const uint* mid_cnt [[buffer(18)]], uint group [[threadgroup_position_in_grid]],
    uint tid [[thread_index_in_threadgroup]]
) {
    int rlen = P.rlen;
    constexpr int pairs_per_group = 32, threads = 128;
    uint64_t base = uint64_t(group) * pairs_per_group;
    uint32_t count = *mid_cnt;
    if (base >= count) return;
    threadgroup uint16_t pending[pairs_per_group * 2 * DV_TOPK];
    threadgroup atomic_uint used;
    if (tid == 0) atomic_store_explicit(&used, 0u, memory_order_relaxed);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    uint32_t tasks = min(uint32_t(pairs_per_group), uint32_t(count - base)) * 2 * DV_TOPK;
    for (uint32_t task = tid; task < tasks; task += threads) {
        uint64_t slot = base + task / (2 * DV_TOPK);
        int end = (task / DV_TOPK) & 1, k = task % DV_TOPK;
        uint32_t pid = mid_idx[slot];
        DvLocus c = (end ? top2 : top1)[uint64_t(pid) * DV_TOPK + k];
        if (c.tid == 0xffffffffu) continue;
        device const uint8_t* raw = (end ? r2_2b : r1_2b) + uint64_t(pid) * rlen;
        int sc = ungapped_score(raw, rlen, c.strand, ref_flat + contig_offs[c.tid], int(contig_lens[c.tid]), c.pos);
        if (sc >= 0) rescue_scores[base * 2 * DV_TOPK + task] = uint16_t(sc * 2 + 1);
        else pending[atomic_fetch_add_explicit(&used, 1u, memory_order_relaxed)] = uint16_t(task);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    uint32_t n = atomic_load_explicit(&used, memory_order_relaxed);
    for (uint32_t i = tid; i < n; i += threads) {
        uint32_t task = pending[i], pid = mid_idx[base + task / (2 * DV_TOPK)];
        int end = (task / DV_TOPK) & 1, k = task % DV_TOPK;
        DvLocus c = (end ? top2 : top1)[uint64_t(pid) * DV_TOPK + k];
        device const uint8_t* raw = (end ? r2_2b : r1_2b) + uint64_t(pid) * rlen;
        int sc = dv_banded_score<16>(raw, rlen, c.strand, ref_flat + contig_offs[c.tid], int(contig_lens[c.tid]), c.pos);
        rescue_scores[base * 2 * DV_TOPK + task] = uint16_t(sc * 2);
    }
}

kernel void dv_score_and_pair_fast_kernel(
    device const DvLocus* top1 [[buffer(2)]],
    device const DvLocus* top2 [[buffer(3)]],
    device const uchar* rep1 [[buffer(4)]],
    device const uchar* rep2 [[buffer(5)]],
    device const uchar* mocc1 [[buffer(6)]],
    device const uchar* mocc2 [[buffer(7)]],
    device uint* slow_idx [[buffer(11)]],
    device atomic_uint* slow_cnt [[buffer(12)]],
    device DvPairOut* out [[buffer(13)]],
    constant DvPairParams& P [[buffer(14)]],
    device const short* isz_pen [[buffer(15)]],
    device const ushort* rescue_scores [[buffer(16)]],
    device const uint* mid_idx [[buffer(17)]],
    device const uint* mid_cnt [[buffer(18)]],
    uint slot [[thread_position_in_grid]]
) {
    if (slot >= *mid_cnt) return;
    uint pid = mid_idx[slot];
    int rlen = P.rlen;
    int pestat_low = P.pestat_low, pestat_high = P.pestat_high;
    device const DvLocus* c1 = top1 + (ulong)pid * (ulong)DV_TOPK;
    device const DvLocus* c2 = top2 + (ulong)pid * (ulong)DV_TOPK;

    device const uint16_t* saved = rescue_scores + uint64_t(slot) * 2 * DV_TOPK;
    int sc1[DV_TOPK], sc2[DV_TOPK];
    uchar ug1[DV_TOPK], ug2[DV_TOPK];
    int n1 = 0, n2 = 0;
    for (int i = 0; i < DV_TOPK; ++i) {
        if (c1[i].tid == 0xFFFFFFFFu) break;
        sc1[i] = saved[i] >> 1;
        ug1[i] = saved[i] & 1;
        n1++;
    }
    for (int j = 0; j < DV_TOPK; ++j) {
        if (c2[j].tid == 0xFFFFFFFFu) break;
        sc2[j] = saved[DV_TOPK + j] >> 1;
        ug2[j] = saved[DV_TOPK + j] & 1;
        n2++;
    }

    int b1 = -1, s1_best = 0, s1_sub = 0, n1_sub = 0;
    ulong b1_h = DV_U64_MAX;
    for (int i = 0; i < n1; ++i) {
        ulong h = pair_tie_hash(pid, c1[i].tid, c1[i].pos, (int)c1[i].strand);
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
    ulong b2_h = DV_U64_MAX;
    for (int j = 0; j < n2; ++j) {
        ulong h = pair_tie_hash(pid ^ 0x55555555u, c2[j].tid, c2[j].pos, (int)c2[j].strand);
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
    int best_tlen = 0;
    ulong best_p_h = DV_U64_MAX;
    unsigned paired1 = 0, paired2 = 0;
    for (int i = 0; i < n1; ++i) {
        if (sc1[i] < 30) continue;
        for (int j = 0; j < n2; ++j) {
            if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
            int fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
            int rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
            int isz = pair_span(fpos, rpos, rlen, pestat_low, pestat_high);
            if (isz < 0) continue;
            int ps = pair_score(sc1[i] + sc2[j], isz, isz_pen);
            paired1 |= 1u << i;
            paired2 |= 1u << j;
            ulong ph = pair_tie_hash(pid, c1[i].tid, c1[i].pos, c2[j].pos);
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
                int fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                int rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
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
        uint pos = atomic_fetch_add_explicit(slow_cnt, 1u, memory_order_relaxed);
        slow_idx[pos] = slot;
        return;
    }

    DvPairOut po = {};
    po.tid1 = 0xFFFFFFFFu; po.tid2 = 0xFFFFFFFFu;
    int unpaired_best = s1_best + s2_best - UNPAIRED_PEN;
    if (best_p_sc >= 60 && best_p_sc >= unpaired_best) {
        po.proper = 1;
        po.tid1 = c1[pi_best].tid; po.tid2 = c2[pj_best].tid; po.pos1 = c1[pi_best].pos; po.pos2 = c2[pj_best].pos;
        po.sc1 = (short)sc1[pi_best]; po.sc2 = (short)sc2[pj_best];
        po.strand1 = (uchar)c1[pi_best].strand; po.strand2 = (uchar)c2[pj_best].strand;
        po.ungapped1 = ug1[pi_best]; po.ungapped2 = ug2[pj_best];
        po.tlen = best_tlen;
        int p_sub = max(sub_p_sc, max(38, unpaired_best));
        uint u1 = 0, u2 = 0; bool tr1 = false, tr2 = false;
        uchar r1_eff = effective_rep_frac(rep1[pid], c1, n1, pi_best, u1, tr1);
        uchar r2_eff = effective_rep_frac(rep2[pid], c2, n2, pj_best, u2, tr2);
        uchar mq1 = 0, mq2 = 0;
        calc_pe_mapq(
            best_p_sc, p_sub, sub_p_sc, n_p_sub,
            po.sc1, winning_sub(c1, pi_best, b1, tied1, po.sc1, s1_best, s1_sub),
            n1_sub, r1_eff, mocc1[pid], u1, tr1,
            po.sc2, winning_sub(c2, pj_best, b2, tied2, po.sc2, s2_best, s2_sub),
            n2_sub, r2_eff, mocc2[pid], u2, tr2,
            rlen, mq1, mq2
        );
        po.mq1 = mq1; po.mq2 = mq2;
    } else {
        po.proper = 0;
        if (b1 >= 0 && s1_best >= 30) {
            po.tid1 = c1[b1].tid; po.pos1 = c1[b1].pos; po.sc1 = (short)s1_best;
            po.strand1 = (uchar)c1[b1].strand; po.ungapped1 = ug1[b1];
            uint u1 = 0; bool tr1 = false;
            uchar r1_eff = effective_rep_frac(rep1[pid], c1, n1, b1, u1, tr1);
            po.mq1 = calc_se_mapq(s1_best, s1_sub, n1_sub, r1_eff, mocc1[pid], rlen, u1, tr1);
        }
        if (b2 >= 0 && s2_best >= 30) {
            po.tid2 = c2[b2].tid; po.pos2 = c2[b2].pos; po.sc2 = (short)s2_best;
            po.strand2 = (uchar)c2[b2].strand; po.ungapped2 = ug2[b2];
            uint u2 = 0; bool tr2 = false;
            uchar r2_eff = effective_rep_frac(rep2[pid], c2, n2, b2, u2, tr2);
            po.mq2 = calc_se_mapq(s2_best, s2_sub, n2_sub, r2_eff, mocc2[pid], rlen, u2, tr2);
        }
    }
    out[pid] = po;
}

kernel void dv_score_and_pair_rescue_kernel(
    device const uchar* r1_2b [[buffer(0)]],
    device const uchar* r2_2b [[buffer(1)]],
    device const DvLocus* top1 [[buffer(2)]],
    device const DvLocus* top2 [[buffer(3)]],
    device const uchar* rep1 [[buffer(4)]],
    device const uchar* rep2 [[buffer(5)]],
    device const uchar* mocc1 [[buffer(6)]],
    device const uchar* mocc2 [[buffer(7)]],
    device const uint* slow_idx [[buffer(8)]],
    device const uint* slow_cnt [[buffer(9)]],
    device const uchar* ref_flat [[buffer(10)]],
    device const ulong* contig_offs [[buffer(11)]],
    device const uint* contig_lens [[buffer(12)]],
    device DvPairOut* out [[buffer(13)]],
    constant DvPairParams& P [[buffer(14)]],
    device const short* isz_pen [[buffer(15)]],
    device const ushort* rescue_scores [[buffer(16)]],
    device const uint* mid_idx [[buffer(17)]],
    uint gid [[thread_position_in_grid]],
    uint gsz [[threads_per_grid]]
) {
    uint n_slow = *slow_cnt;
    int rlen = P.rlen;
    int pestat_low = P.pestat_low, pestat_high = P.pestat_high;
    int lane = int(gid & 31u);
    for (uint si = gid / 32; si < n_slow; si += gsz / 32) {
        uint slot = slow_idx[si];
        uint32_t pid = mid_idx[slot];
        device const uchar* raw1 = r1_2b + (ulong)pid * (ulong)rlen;
        device const uchar* raw2 = r2_2b + (ulong)pid * (ulong)rlen;
        device const DvLocus* c1 = top1 + (ulong)pid * (ulong)DV_TOPK;
        device const DvLocus* c2 = top2 + (ulong)pid * (ulong)DV_TOPK;

        int sc1[DV_TOPK], sc2[DV_TOPK];
        uchar ug1[DV_TOPK], ug2[DV_TOPK];
        int n1 = 0, n2 = 0;
        device const uint16_t* saved = rescue_scores + (ulong)slot * 2 * DV_TOPK;
        int t1_a = -1, t1_b = -1;
        for (int i = 0; i < DV_TOPK; ++i) {
            if (c1[i].tid == 0xFFFFFFFFu) break;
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
                device const uchar* rc = ref_flat + contig_offs[c1[i].tid];
                int cl = (int)contig_lens[c1[i].tid];
                int wsc = dv_wave_score<56>(raw1, rlen, (uchar)c1[i].strand, rc, cl, c1[i].pos, lane);
                if (wsc > sc1[i]) { sc1[i] = wsc; ug1[i] = 0; }
            }
        }
        int t2_a = -1, t2_b = -1;
        for (int j = 0; j < DV_TOPK; ++j) {
            if (c2[j].tid == 0xFFFFFFFFu) break;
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
                device const uchar* rc = ref_flat + contig_offs[c2[j].tid];
                int cl = (int)contig_lens[c2[j].tid];
                int wsc = dv_wave_score<56>(raw2, rlen, (uchar)c2[j].strand, rc, cl, c2[j].pos, lane);
                if (wsc > sc2[j]) { sc2[j] = wsc; ug2[j] = 0; }
            }
        }

        int b1 = -1, s1_best = 0, s1_sub = 0, n1_sub = 0;
        ulong b1_h = DV_U64_MAX;
        for (int i = 0; i < n1; ++i) {
            ulong h = pair_tie_hash(pid, c1[i].tid, c1[i].pos, (int)c1[i].strand);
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
        ulong b2_h = DV_U64_MAX;
        for (int j = 0; j < n2; ++j) {
            ulong h = pair_tie_hash(pid ^ 0x55555555u, c2[j].tid, c2[j].pos, (int)c2[j].strand);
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
        int best_tlen = 0;
        ulong best_p_h = DV_U64_MAX;
        unsigned paired1 = 0, paired2 = 0;
        for (int i = 0; i < n1; ++i) {
            if (sc1[i] < 30) continue;
            for (int j = 0; j < n2; ++j) {
                if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
                int fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                int rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
                int isz = pair_span(fpos, rpos, rlen, pestat_low, pestat_high);
                if (isz < 0) continue;
                int ps = pair_score(sc1[i] + sc2[j], isz, isz_pen);
                if (sc2[j] >= rlen - 12) paired1 |= 1u << i;
                if (sc1[i] >= rlen - 12) paired2 |= 1u << j;
                ulong ph = pair_tie_hash(pid, c1[i].tid, c1[i].pos, c2[j].pos);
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
                    int fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                    int rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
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
        st.win_st1   = (pi_best >= 0) ? (uchar)c1[pi_best].strand : 0;
        st.win_st2   = (pj_best >= 0) ? (uchar)c2[pj_best].strand : 0;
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
            device const DvLocus* anchors = end == 0 ? c1 : c2;
            thread const int* scores = end == 0 ? sc1 : sc2;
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
                int ceiling = scores[i] + P.mate_ceiling;
                if (ceiling <= st.sub_p_sc && ceiling < st.best_p_sc - 15) break;
                skip |= 1u << i;
                DvLocus anchor = anchors[i];
                uchar strand = (uchar)anchor.strand, mate_st = strand ^ 1;
                if (!prepared[mate_st]) {
                    prepare_rescue_seeds(seeds[mate_st], end == 0 ? raw2 : raw1, rlen, mate_st);
                    prepared[mate_st] = true;
                }
                int rp = 0, rsc = 0, second = 0;
                uchar rug = 0;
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

        DvPairOut po = {};
        po.tid1 = 0xFFFFFFFFu; po.tid2 = 0xFFFFFFFFu;
        // A rescued end also supplies an independent alignment for the unpaired hypothesis.
        int unpaired_best = max(s1_best, st.win_sc1) + max(s2_best, st.win_sc2) - UNPAIRED_PEN;
        if (st.best_p_sc >= 60 && st.best_p_sc >= unpaired_best) {
            po.proper = 1;
            po.tid1 = st.win_tid; po.tid2 = st.win_tid; po.pos1 = st.win_pos1; po.pos2 = st.win_pos2;
            po.sc1 = (short)st.win_sc1; po.sc2 = (short)st.win_sc2;
            po.strand1 = st.win_st1; po.strand2 = st.win_st2;
            po.ungapped1 = st.win_ug1; po.ungapped2 = st.win_ug2;
            po.tlen = st.best_tlen;
            int p_sub = max(st.sub_p_sc, max(38, unpaired_best));
            uint u1 = 0, u2 = 0; bool tr1 = false, tr2 = false;
            uchar r1_eff = effective_rep_frac(rep1[pid], c1, n1, st.win_i1, u1, tr1);
            uchar r2_eff = effective_rep_frac(rep2[pid], c2, n2, st.win_i2, u2, tr2);
            uchar mq1 = 0, mq2 = 0;
            calc_pe_mapq(
                st.best_p_sc, p_sub, st.sub_p_sc, st.n_p_sub,
                po.sc1, winning_sub(c1, st.win_i1, b1, st.tied1, po.sc1, s1_best, s1_sub),
                n1_sub, r1_eff, mocc1[pid], u1, tr1,
                po.sc2, winning_sub(c2, st.win_i2, b2, st.tied2, po.sc2, s2_best, s2_sub),
                n2_sub, r2_eff, mocc2[pid], u2, tr2,
                rlen, mq1, mq2
            );
            po.mq1 = mq1; po.mq2 = mq2;
        } else {
            po.proper = 0;
            if (b1 >= 0 && s1_best >= 30) {
                po.tid1 = c1[b1].tid; po.pos1 = c1[b1].pos; po.sc1 = (short)s1_best;
                po.strand1 = (uchar)c1[b1].strand; po.ungapped1 = ug1[b1];
                uint u1 = 0; bool tr1 = false;
                uchar r1_eff = effective_rep_frac(rep1[pid], c1, n1, b1, u1, tr1);
                po.mq1 = calc_se_mapq(s1_best, s1_sub, n1_sub, r1_eff, mocc1[pid], rlen, u1, tr1);
            }
            if (b2 >= 0 && s2_best >= 30) {
                po.tid2 = c2[b2].tid; po.pos2 = c2[b2].pos; po.sc2 = (short)s2_best;
                po.strand2 = (uchar)c2[b2].strand; po.ungapped2 = ug2[b2];
                uint u2 = 0; bool tr2 = false;
                uchar r2_eff = effective_rep_frac(rep2[pid], c2, n2, b2, u2, tr2);
                po.mq2 = calc_se_mapq(s2_best, s2_sub, n2_sub, r2_eff, mocc2[pid], rlen, u2, tr2);
            }
        }
        if (lane == 0) out[pid] = po;
    }
}
