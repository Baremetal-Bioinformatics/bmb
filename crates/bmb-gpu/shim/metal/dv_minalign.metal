// Metal 3.1 clean-room port of `shim/dv_minalign.cu` for `bmb run --caller deepvariant`.
//
// Operates directly on zero-copy `MTLResourceStorageModeShared` buffers wrapping
// 2 MiB-aligned `HostBuf` memory on Apple Silicon unified memory:
// - Stage 1a (`dv_seed_unique_kernel`): register-only fast path for unique reads.
// - Stage 1b (`dv_seed_repeat_kernel`): simdgroup-cooperative threadgroup SRAM
//   128-slot open-addressed table with deterministic lane-0 sequential admission
//   tracking `min(diag)` per admitting rarest minimizer (`s_first_oi`).
// - Stage 2a (`dv_score_and_pair_fast_kernel`): ungapped fast path + banded +/-16
//   BWA-MEM SW + paired-end scoring & MAPQ calibration.
// - Stage 2b (`dv_score_and_pair_rescue_kernel`): compacted +/-1 kb 11-mer mate
//   rescue with runner-up verification.
#include <metal_stdlib>
using namespace metal;

constant int DV_K = 21;
constant int DV_W = 11;
constant ulong DV_KMASK = (1UL << (2 * DV_K)) - 1UL;
constant int DV_TOPK = 8;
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

static inline int extract_read_minimizers(
    device const uchar* seq, int rlen,
    threadgroup ulong* m_kmer, threadgroup ushort* m_qpos, threadgroup uchar* m_strand
) {
    int n_min = 0;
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
    int nu = 0, n_u = 0, n_valid = 0, n_rep = 0, n_min = 0;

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
            DvLocus top[DV_TOPK];
            for (int t = 0; t < DV_TOPK; ++t) top[t] = {0xFFFFFFFFu, 0, 0, 0, 0};
            for (int i = 0; i < nu; ++i) {
                DvLocus cand = {(uint)(uk[i] >> 25), up[i], (ushort)uc[i], (ushort)((uk[i] >> 24) & 1UL), 0};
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

static inline bool locus_better(DvLocus a, DvLocus b) {
    if (a.score != b.score) return a.score > b.score;
    if (a.tid != b.tid) return a.tid < b.tid;
    if (a.pos != b.pos) return a.pos < b.pos;
    return a.strand < b.strand;
}

kernel void dv_seed_repeat_kernel(
    device const uchar* reads2b [[buffer(0)]],
    device const DvSlot* ht [[buffer(1)]],
    device const ulong* postings [[buffer(2)]],
    device const uint* slow_idx [[buffer(3)]],
    device const uint* slow_cnt [[buffer(4)]],
    device DvLocus* out_top [[buffer(5)]],
    device uchar* out_rep_frac [[buffer(6)]],
    device uchar* out_min_occ [[buffer(7)]],
    constant DvSeedParams& P [[buffer(8)]],
    uint tg_id [[threadgroup_position_in_grid]],
    uint num_tgs [[threadgroups_per_grid]],
    uint tid_in_tg [[thread_index_in_threadgroup]]
) {
    // 4 simdgroups (128 threads) per threadgroup -> ~16 KiB threadgroup SRAM.
    constexpr int WARPS_PER_BLK = 4;
    constexpr int LTAB = 128;
    constexpr uint LMASK = LTAB - 1;

    threadgroup ulong  s_key[WARPS_PER_BLK][LTAB];
    threadgroup int    s_pos[WARPS_PER_BLK][LTAB];
    threadgroup uint   s_cnt[WARPS_PER_BLK][LTAB];
    threadgroup uint   s_ucnt[WARPS_PER_BLK][LTAB];
    threadgroup uchar  s_first_oi[WARPS_PER_BLK][LTAB];
    threadgroup ulong  s_blk_bk[WARPS_PER_BLK][32];
    threadgroup int    s_blk_diag[WARPS_PER_BLK][32];
    threadgroup ulong  s_kmer[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup ulong  s_val[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup uint   s_occ[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup ushort s_qpos[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup uchar  s_strand[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup uchar  s_ord[WARPS_PER_BLK][DV_MAX_MIN];
    threadgroup uint   s_nused[WARPS_PER_BLK];
    threadgroup uint   s_max_cnt[WARPS_PER_BLK];
    threadgroup int    s_meta[WARPS_PER_BLK][3];

    const int w = (int)(tid_in_tg >> 5);
    const int lane = (int)(tid_in_tg & 31u);
    const uint warp_global = tg_id * (uint)WARPS_PER_BLK + (uint)w;
    const uint total_warps = num_tgs * (uint)WARPS_PER_BLK;
    const uint n_slow = *slow_cnt;
    const int rlen = P.rlen;
    const ulong ht_mask = P.ht_mask;
    const uint max_occ = P.max_occ;

    for (uint si = warp_global; si < n_slow; si += total_warps) {
        uint rid = slow_idx[si];
        device const uchar* seq = reads2b + (ulong)rid * (ulong)rlen;

        for (int i = lane; i < LTAB; i += 32) {
            s_key[w][i] = DV_U64_MAX;
            s_pos[w][i] = 0;
            s_cnt[w][i] = 0u;
            s_ucnt[w][i] = 0u;
            s_first_oi[w][i] = 255u;
        }
        if (lane == 0) {
            s_meta[w][0] = extract_read_minimizers(seq, rlen, s_kmer[w], s_qpos[w], s_strand[w]);
            s_nused[w] = 0u;
            s_max_cnt[w] = 0u;
        }
        simdgroup_barrier(mem_flags::mem_threadgroup);

        int n_min = s_meta[w][0];
        for (int m = lane; m < n_min; m += 32) {
            ulong k = s_kmer[w][m], target = k + 1UL;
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
            int n_valid = 0, n_rep = 0;
            for (int m = 0; m < n_min; ++m) {
                uint occ = s_occ[w][m];
                if (occ > max_occ) { n_rep++; continue; }
                if (occ == 0) continue;
                int ins = n_valid++;
                while (ins > 0 && occ < s_occ[w][s_ord[w][ins - 1]]) {
                    s_ord[w][ins] = s_ord[w][ins - 1];
                    ins--;
                }
                s_ord[w][ins] = (uchar)m;
            }
            s_meta[w][1] = n_valid;
            s_meta[w][2] = n_rep;
        }
        simdgroup_barrier(mem_flags::mem_threadgroup);

        int n_valid = s_meta[w][1];
        int n_rep = s_meta[w][2];

        for (int oi = 0; oi < n_valid; ++oi) {
            int m = (int)s_ord[w][oi];
            uint occ = s_occ[w][m];
            if (oi >= 8 && s_max_cnt[w] >= 8u && occ > 48u) break;
            ulong val = s_val[w][m];
            uint qpos = (uint)s_qpos[w][m], qst = (uint)s_strand[w][m];

            for (uint base = 0; base < occ; base += 32u) {
                uint j = base + (uint)lane;
                if (j < occ) {
                    ulong hit = (occ == 1u) ? val : postings[val + (ulong)j];
                    uint tid = (uint)(hit >> 33);
                    int rpos = (int)((hit >> 1) & 0xFFFFFFFFUL);
                    uint rst = (uint)(hit & 1UL), is_rev = (rst ^ qst);
                    int diag = is_rev ? (rpos - (rlen - DV_K - (int)qpos)) : (rpos - (int)qpos);
                    if (diag < 0) diag = 0;
                    s_blk_bk[w][lane] = ((ulong)tid << 25) | ((ulong)is_rev << 24) | ((ulong)(diag >> 7) & 0xFFFFFFUL);
                    s_blk_diag[w][lane] = diag;
                }
                simdgroup_barrier(mem_flags::mem_threadgroup);
                if (lane == 0) {
                    uint n_chunk = min(32u, occ - base);
                    for (uint ci = 0; ci < n_chunk; ++ci) {
                        ulong bk = s_blk_bk[w][ci];
                        int diag = s_blk_diag[w][ci];
                        uint h = (uint)((bk ^ (bk >> 13) ^ (bk >> 27)) & LMASK);
                        for (int pr = 0; pr < 24; ++pr) {
                            uint sl = (h + (uint)pr) & LMASK;
                            ulong sk = s_key[w][sl];
                            if (sk == bk) {
                                if (s_first_oi[w][sl] == (uchar)oi && diag < s_pos[w][sl]) {
                                    s_pos[w][sl] = diag;
                                }
                                uint nc = ++s_cnt[w][sl];
                                if (occ == 1u) ++s_ucnt[w][sl];
                                if (nc > s_max_cnt[w]) s_max_cnt[w] = nc;
                                break;
                            }
                            if (sk == DV_U64_MAX) {
                                if (s_nused[w] >= 104u) break;
                                s_key[w][sl] = bk;
                                s_pos[w][sl] = diag;
                                s_first_oi[w][sl] = (uchar)oi;
                                ++s_nused[w];
                                uint nc = ++s_cnt[w][sl];
                                if (occ == 1u) ++s_ucnt[w][sl];
                                if (nc > s_max_cnt[w]) s_max_cnt[w] = nc;
                                break;
                            }
                        }
                    }
                }
                simdgroup_barrier(mem_flags::mem_threadgroup);
            }
        }

        if (lane == 0) {
            DvLocus top[DV_TOPK];
            uint top_u[DV_TOPK];
            for (int t = 0; t < DV_TOPK; ++t) {
                top[t] = {0xFFFFFFFFu, 0, 0, 0, 0};
                top_u[t] = 0u;
            }
            for (int sl = 0; sl < LTAB; ++sl) {
                ulong bk = s_key[w][sl];
                if (bk == DV_U64_MAX) continue;
                ushort c = (ushort)min(250u, s_cnt[w][sl]);
                DvLocus cand = {(uint)(bk >> 25), s_pos[w][sl], c, (ushort)((bk >> 24) & 1UL), 0};
                if (!locus_better(cand, top[DV_TOPK - 1])) continue;
                uint cu = s_ucnt[w][sl];
                int p = DV_TOPK - 1;
                while (p > 0 && locus_better(cand, top[p - 1])) {
                    top[p] = top[p - 1];
                    top_u[p] = top_u[p - 1];
                    p--;
                }
                top[p] = cand;
                top_u[p] = cu;
            }
            for (int t = 0; t < DV_TOPK; ++t) out_top[(ulong)rid * (ulong)DV_TOPK + (ulong)t] = top[t];
            uchar raw_rep = (n_min > 0) ? (uchar)((100 * n_rep) / n_min) : 100;
            uint u_best = top_u[0];
            uint u_sec = 0u;
            for (int t = 1; t < DV_TOPK; ++t) {
                if (top[t].tid != 0xFFFFFFFFu &&
                    (top[t].tid != top[0].tid || abs(top[t].pos - top[0].pos) > 50)) {
                    if (top_u[t] > u_sec) u_sec = top_u[t];
                }
            }
            if (u_best >= 3u && u_sec <= 1u) {
                out_rep_frac[rid] = 0;
            } else if (u_best >= 2u && u_best >= u_sec + 2u) {
                out_rep_frac[rid] = (uchar)(raw_rep / 3u);
            } else {
                out_rep_frac[rid] = raw_rep;
            }
            out_min_occ[rid] = (n_valid > 0) ? (uchar)min(255u, s_occ[w][s_ord[w][0]]) : 255;
        }
        simdgroup_barrier(mem_flags::mem_threadgroup);
    }
}

static inline uchar oriented_base(device const uchar* raw, int rlen, int i, uchar is_rev) {
    if (!is_rev) return raw[i];
    uchar b = raw[rlen - 1 - i];
    return (b < 4) ? (uchar)(3 - b) : 4;
}

static int score_candidate_gpu(
    device const uchar* raw, int rlen, uchar is_rev,
    device const uchar* ref_contig, int clen, int est_pos, thread uchar& is_ungapped
) {
    is_ungapped = 0;
    if (est_pos >= 0 && est_pos + rlen <= clen) {
        device const uchar* rp = ref_contig + est_pos;
        int sc = 0, mm = 0;
        for (int i = 0; i < rlen; ++i) {
            uchar qb = oriented_base(raw, rlen, i, is_rev);
            uchar rb = rp[i];
            if (qb >= 4 || rb >= 4) { sc -= 1; mm++; }
            else if (qb == rb) sc += 1;
            else { sc -= 4; mm++; }
        }
        if (mm <= 2) { is_ungapped = 1; return sc; }
    }
    constexpr int B = 16, BW = 2 * B + 1;
    constexpr short NEG = -15000;
    short H[BW], E[BW];
    for (int d = 0; d < BW; ++d) { H[d] = 0; E[d] = NEG; }
    int best_local = 0, best_clipped = 0;
    for (int i = 0; i < rlen; ++i) {
        uchar qb = oriented_base(raw, rlen, i, is_rev);
        int rbase = est_pos + i - B;
        short F = NEG, h_floor = -5;
        for (int d = 0; d < BW; ++d) {
            int rj = rbase + d;
            short sub = -1;
            if (rj >= 0 && rj < clen) {
                uchar rb = ref_contig[rj];
                if (qb < 4 && rb < 4) sub = (qb == rb) ? 1 : -4;
            } else {
                sub = -4;
            }
            short h_m = (short)(H[d] + sub);
            short h_ins = (d + 1 < BW) ? max((short)(H[d + 1] - 7), (short)(E[d + 1] - 1)) : NEG;
            short h = max(h_floor, max(h_m, max(h_ins, F)));
            E[d] = h_ins;
            F = max((short)(h - 7), (short)(F - 1));
            H[d] = h;
            if ((int)h > best_local) best_local = (int)h;
            if (i == rlen - 1 && (int)h > best_clipped) best_clipped = (int)h;
        }
    }
    return max(best_clipped, best_local - 5);
}

static void mate_rescue_gpu(
    device const uchar* raw_mate, int rlen, uchar is_rev,
    device const uchar* ref_contig, int clen,
    int win_start, int win_end, thread int& out_pos, thread int& out_sc, thread uchar& out_ungapped
) {
    out_sc = 0; out_pos = 0; out_ungapped = 0;
    if (win_start < 0) win_start = 0;
    if (win_end > clen) win_end = clen;
    if (win_end - win_start < rlen) return;
    uint qk[8]; int qp[8]; int nk = 0;
    int stride = max(1, (rlen - 20) / 8);
    for (int t = 0; t < 8; ++t) {
        int off = 8 + t * stride;
        if (off + 11 > rlen) break;
        uint km = 0; bool ok = true;
        for (int j = 0; j < 11; ++j) {
            uchar b = oriented_base(raw_mate, rlen, off + j, is_rev);
            if (b >= 4) { ok = false; break; }
            km = (km << 2) | (uint)b;
        }
        if (ok) { qk[nk] = km; qp[nk] = off; nk++; }
    }
    if (nk == 0) return;
    int cand_pos[3]; int cand_hits[3] = {0, 0, 0}; int nc = 0;
    uint rk = 0; int valid = 0; constexpr uint MASK11 = (1u << 22) - 1u;
    for (int p = win_start; p < win_end; ++p) {
        uchar b = ref_contig[p];
        if (b >= 4) { valid = 0; continue; }
        rk = ((rk << 2) | (uint)b) & MASK11;
        if (++valid < 11) continue;
        int rpos = p - 10;
        for (int t = 0; t < nk; ++t) if (rk == qk[t]) {
            int est = max(0, rpos - qp[t]);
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
        uchar ug = 0;
        int sc = score_candidate_gpu(raw_mate, rlen, is_rev, ref_contig, clen, cand_pos[c], ug);
        if (sc > out_sc) { out_sc = sc; out_pos = cand_pos[c]; out_ungapped = ug; }
    }
}

static inline uchar calc_se_mapq(int s1, int s2, int n_sub, uchar rep_frac, uchar min_occ, int rlen) {
    if (s1 < 30) return 0;
    int sub = max(s2, 19);
    if (sub >= s1) return 0;
    if (min_occ > 16 && rep_frac >= 50 && s2 == 0) return 0;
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
    if (s2 >= 30 && n_sub == 0) {
        if (s1 - s2 >= 15) eff_rep *= 0.25f;
        else if (s1 - s2 >= 12) eff_rep *= 0.50f;
    }
    q *= (1.0f - eff_rep / 100.0f);
    return (uchar)(q + 0.499f);
}

static inline void calc_pe_mapq(
    int best_p_sc, int p_sub, int sub_p_sc, int n_p_sub,
    int sc1, int s1_sub, int n1_sub, uchar rep1, uchar mocc1,
    int sc2, int s2_sub, int n2_sub, uchar rep2, uchar mocc2,
    int rlen, thread uchar& out_mq1, thread uchar& out_mq2
) {
    float pid_bwa = fmax(0.0f, 1.0f - (float)(2 * rlen - best_p_sc) / (5.0f * (float)(2 * rlen)));
    float pid_len = fmax(0.0f, (float)best_p_sc / (float)(2 * rlen));
    float pident  = fmin(pid_bwa, pid_len);
    float qp = 6.02f * (float)max(0, best_p_sc - p_sub) * pident * pident;
    if (n_p_sub > 0) qp -= 4.343f * log((float)(n_p_sub + 1));
    if (qp < 0.0f) qp = 0.0f;
    if (qp > 60.0f) qp = 60.0f;

    uchar q1_se = calc_se_mapq(sc1, s1_sub, n1_sub, rep1, mocc1, rlen);
    uchar q2_se = calc_se_mapq(sc2, s2_sub, n2_sub, rep2, mocc2, rlen);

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

    int b_mq1 = (q2_se >= 20) ? min(q_pair, (int)q1_se + 40)
              : (q1_se >= 10 && q2_se >= 10) ? min(q_pair, (int)q1_se + 30)
              : (q1_se > 0) ? min(q_pair, (int)q1_se + 10) : 0;
    int b_mq2 = (q1_se >= 20) ? min(q_pair, (int)q2_se + 40)
              : (q1_se >= 10 && q2_se >= 10) ? min(q_pair, (int)q2_se + 30)
              : (q2_se > 0) ? min(q_pair, (int)q2_se + 10) : 0;
    out_mq1 = (uchar)min(60, max((int)q1_se, b_mq1));
    out_mq2 = (uchar)min(60, max((int)q2_se, b_mq2));
}

kernel void dv_score_and_pair_fast_kernel(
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
    device uint* slow_idx [[buffer(11)]],
    device atomic_uint* slow_cnt [[buffer(12)]],
    device DvPairOut* out [[buffer(13)]],
    constant DvPairParams& P [[buffer(14)]],
    uint pid [[thread_position_in_grid]]
) {
    if (pid >= P.n_pairs) return;
    int rlen = P.rlen;
    device const uchar* raw1 = r1_2b + (ulong)pid * (ulong)rlen;
    device const uchar* raw2 = r2_2b + (ulong)pid * (ulong)rlen;
    device const DvLocus* c1 = top1 + (ulong)pid * (ulong)DV_TOPK;
    device const DvLocus* c2 = top2 + (ulong)pid * (ulong)DV_TOPK;

    int sc1[DV_TOPK], sc2[DV_TOPK];
    uchar ug1[DV_TOPK], ug2[DV_TOPK];
    int n1 = 0, n2 = 0;
    for (int i = 0; i < DV_TOPK; ++i) {
        if (c1[i].tid == 0xFFFFFFFFu) break;
        sc1[i] = score_candidate_gpu(raw1, rlen, (uchar)c1[i].strand, ref_flat + contig_offs[c1[i].tid], (int)contig_lens[c1[i].tid], c1[i].pos, ug1[i]);
        n1++;
    }
    for (int j = 0; j < DV_TOPK; ++j) {
        if (c2[j].tid == 0xFFFFFFFFu) break;
        sc2[j] = score_candidate_gpu(raw2, rlen, (uchar)c2[j].strand, ref_flat + contig_offs[c2[j].tid], (int)contig_lens[c2[j].tid], c2[j].pos, ug2[j]);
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
    int best_tlen = 0;
    for (int i = 0; i < n1; ++i) {
        if (sc1[i] < 30) continue;
        for (int j = 0; j < n2; ++j) {
            if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
            int fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
            int rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
            int isz = (rpos + rlen) - fpos;
            if (isz < 0 || isz > 1500) continue;
            int ps = sc1[i] + sc2[j];
            if (ps > best_p_sc) {
                best_p_sc = ps; pi_best = i; pj_best = j; best_tlen = isz;
            }
        }
    }
    if (best_p_sc < 200) {
        uint pos = atomic_fetch_add_explicit(slow_cnt, 1u, memory_order_relaxed);
        slow_idx[pos] = pid;
        return;
    }
    if (pi_best >= 0) {
        for (int i = 0; i < n1; ++i) {
            if (sc1[i] < 30) continue;
            for (int j = 0; j < n2; ++j) {
                if (i == pi_best && j == pj_best) continue;
                if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
                int fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                int rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
                int isz = (rpos + rlen) - fpos;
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
        int p_sub = (pi_best == b1 && pj_best == b2) ? max(sub_p_sc, 38) : max(sub_p_sc, max(38, unpaired_best));
        uchar mq1 = 0, mq2 = 0;
        calc_pe_mapq(
            best_p_sc, p_sub, sub_p_sc, n_p_sub,
            po.sc1, s1_sub, n1_sub, rep1[pid], mocc1[pid],
            po.sc2, s2_sub, n2_sub, rep2[pid], mocc2[pid],
            rlen, mq1, mq2
        );
        po.mq1 = mq1; po.mq2 = mq2;
    } else {
        po.proper = 0;
        if (b1 >= 0 && s1_best >= 30) {
            po.tid1 = c1[b1].tid; po.pos1 = c1[b1].pos; po.sc1 = (short)s1_best;
            po.strand1 = (uchar)c1[b1].strand; po.ungapped1 = ug1[b1];
            po.mq1 = calc_se_mapq(s1_best, s1_sub, n1_sub, rep1[pid], mocc1[pid], rlen);
        }
        if (b2 >= 0 && s2_best >= 30) {
            po.tid2 = c2[b2].tid; po.pos2 = c2[b2].pos; po.sc2 = (short)s2_best;
            po.strand2 = (uchar)c2[b2].strand; po.ungapped2 = ug2[b2];
            po.mq2 = calc_se_mapq(s2_best, s2_sub, n2_sub, rep2[pid], mocc2[pid], rlen);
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
    uint gid [[thread_position_in_grid]],
    uint gsz [[threads_per_grid]]
) {
    uint n_slow = *slow_cnt;
    int rlen = P.rlen;
    for (uint si = gid; si < n_slow; si += gsz) {
        uint pid = slow_idx[si];
        device const uchar* raw1 = r1_2b + (ulong)pid * (ulong)rlen;
        device const uchar* raw2 = r2_2b + (ulong)pid * (ulong)rlen;
        device const DvLocus* c1 = top1 + (ulong)pid * (ulong)DV_TOPK;
        device const DvLocus* c2 = top2 + (ulong)pid * (ulong)DV_TOPK;

        int sc1[DV_TOPK], sc2[DV_TOPK];
        uchar ug1[DV_TOPK], ug2[DV_TOPK];
        int n1 = 0, n2 = 0;
        for (int i = 0; i < DV_TOPK; ++i) {
            if (c1[i].tid == 0xFFFFFFFFu) break;
            sc1[i] = score_candidate_gpu(raw1, rlen, (uchar)c1[i].strand, ref_flat + contig_offs[c1[i].tid], (int)contig_lens[c1[i].tid], c1[i].pos, ug1[i]);
            n1++;
        }
        for (int j = 0; j < DV_TOPK; ++j) {
            if (c2[j].tid == 0xFFFFFFFFu) break;
            sc2[j] = score_candidate_gpu(raw2, rlen, (uchar)c2[j].strand, ref_flat + contig_offs[c2[j].tid], (int)contig_lens[c2[j].tid], c2[j].pos, ug2[j]);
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
        int best_tlen = 0;
        for (int i = 0; i < n1; ++i) {
            if (sc1[i] < 30) continue;
            for (int j = 0; j < n2; ++j) {
                if (sc2[j] < 30 || c1[i].tid != c2[j].tid || c1[i].strand == c2[j].strand) continue;
                int fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                int rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
                int isz = (rpos + rlen) - fpos;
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
                    int fpos = c1[i].strand ? c2[j].pos : c1[i].pos;
                    int rpos = c1[i].strand ? c1[i].pos : c2[j].pos;
                    int isz = (rpos + rlen) - fpos;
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

        DvPairOut po = {};
        po.tid1 = 0xFFFFFFFFu; po.tid2 = 0xFFFFFFFFu;
        bool rescued = false;
        int resc_pos1 = 0, resc_pos2 = 0;
        int resc_sc1 = 0, resc_sc2 = 0;
        uchar resc_st1 = 0, resc_st2 = 0, resc_ug1 = 0, resc_ug2 = 0;
        uint resc_tid = 0xFFFFFFFFu;

        if (b1 >= 0 && s1_best >= 70) {
            uint tid = c1[b1].tid; uchar est_st2 = (uchar)(c1[b1].strand ^ 1);
            int w0 = est_st2 ? (c1[b1].pos - 50) : (c1[b1].pos - 1000);
            int w1 = est_st2 ? (c1[b1].pos + 1100) : (c1[b1].pos + 200);
            int rp = 0; int rsc = 0; uchar rug = 0;
            mate_rescue_gpu(raw2, rlen, est_st2, ref_flat + contig_offs[tid], (int)contig_lens[tid], w0, w1, rp, rsc, rug);
            if (rsc >= 40 && s1_best + rsc > best_p_sc) {
                rescued = true; resc_tid = tid;
                resc_pos1 = c1[b1].pos; resc_sc1 = s1_best; resc_st1 = (uchar)c1[b1].strand; resc_ug1 = ug1[b1];
                resc_pos2 = rp; resc_sc2 = rsc; resc_st2 = est_st2; resc_ug2 = rug;
                if (best_p_sc > sub_p_sc) sub_p_sc = best_p_sc;
                best_p_sc = s1_best + rsc;
                int fp = resc_st1 ? resc_pos2 : resc_pos1, rrp = resc_st1 ? resc_pos1 : resc_pos2;
                best_tlen = (rrp + rlen) - fp;
                if (b1_sub >= 0 && s1_sub >= s1_best - 25) {
                    uint stid = c1[b1_sub].tid; uchar sest = (uchar)(c1[b1_sub].strand ^ 1);
                    int sw0 = sest ? (c1[b1_sub].pos - 50) : (c1[b1_sub].pos - 1000);
                    int sw1 = sest ? (c1[b1_sub].pos + 1100) : (c1[b1_sub].pos + 200);
                    int srp = 0; int srsc = 0; uchar srug = 0;
                    mate_rescue_gpu(raw2, rlen, sest, ref_flat + contig_offs[stid], (int)contig_lens[stid], sw0, sw1, srp, srsc, srug);
                    if (srsc >= 40) {
                        int sps = s1_sub + srsc;
                        if (sps > best_p_sc) {
                            sub_p_sc = max(sub_p_sc, best_p_sc);
                            best_p_sc = sps; resc_tid = stid;
                            resc_pos1 = c1[b1_sub].pos; resc_sc1 = s1_sub; resc_st1 = (uchar)c1[b1_sub].strand; resc_ug1 = ug1[b1_sub];
                            resc_pos2 = srp; resc_sc2 = srsc; resc_st2 = sest; resc_ug2 = srug;
                            int fp2 = resc_st1 ? resc_pos2 : resc_pos1, rrp2 = resc_st1 ? resc_pos1 : resc_pos2;
                            best_tlen = (rrp2 + rlen) - fp2;
                        } else if (sps > sub_p_sc) {
                            sub_p_sc = sps;
                        }
                    }
                }
            }
        }
        if (b2 >= 0 && s2_best >= 70) {
            uint tid = c2[b2].tid; uchar est_st1 = (uchar)(c2[b2].strand ^ 1);
            int w0 = est_st1 ? (c2[b2].pos - 50) : (c2[b2].pos - 1000);
            int w1 = est_st1 ? (c2[b2].pos + 1100) : (c2[b2].pos + 200);
            int rp = 0; int rsc = 0; uchar rug = 0;
            mate_rescue_gpu(raw1, rlen, est_st1, ref_flat + contig_offs[tid], (int)contig_lens[tid], w0, w1, rp, rsc, rug);
            if (rsc >= 40 && s2_best + rsc > best_p_sc) {
                rescued = true; resc_tid = tid;
                resc_pos1 = rp; resc_sc1 = rsc; resc_st1 = est_st1; resc_ug1 = rug;
                resc_pos2 = c2[b2].pos; resc_sc2 = s2_best; resc_st2 = (uchar)c2[b2].strand; resc_ug2 = ug2[b2];
                if (best_p_sc > sub_p_sc) sub_p_sc = best_p_sc;
                best_p_sc = s2_best + rsc;
                int fp = resc_st1 ? resc_pos2 : resc_pos1, rrp = resc_st1 ? resc_pos1 : resc_pos2;
                best_tlen = (rrp + rlen) - fp;
                if (b2_sub >= 0 && s2_sub >= s2_best - 25) {
                    uint stid = c2[b2_sub].tid; uchar sest = (uchar)(c2[b2_sub].strand ^ 1);
                    int sw0 = sest ? (c2[b2_sub].pos - 50) : (c2[b2_sub].pos - 1000);
                    int sw1 = sest ? (c2[b2_sub].pos + 1100) : (c2[b2_sub].pos + 200);
                    int srp = 0; int srsc = 0; uchar srug = 0;
                    mate_rescue_gpu(raw1, rlen, sest, ref_flat + contig_offs[stid], (int)contig_lens[stid], sw0, sw1, srp, srsc, srug);
                    if (srsc >= 40) {
                        int sps = s2_sub + srsc;
                        if (sps > best_p_sc) {
                            sub_p_sc = max(sub_p_sc, best_p_sc);
                            best_p_sc = sps; resc_tid = stid;
                            resc_pos1 = srp; resc_sc1 = srsc; resc_st1 = sest; resc_ug1 = srug;
                            resc_pos2 = c2[b2_sub].pos; resc_sc2 = s2_sub; resc_st2 = (uchar)c2[b2_sub].strand; resc_ug2 = ug2[b2_sub];
                            int fp2 = resc_st1 ? resc_pos2 : resc_pos1, rrp2 = resc_st1 ? resc_pos1 : resc_pos2;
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
                po.sc1 = (short)resc_sc1; po.sc2 = (short)resc_sc2; po.strand1 = resc_st1; po.strand2 = resc_st2;
                po.ungapped1 = resc_ug1; po.ungapped2 = resc_ug2;
            } else {
                po.tid1 = c1[pi_best].tid; po.tid2 = c2[pj_best].tid; po.pos1 = c1[pi_best].pos; po.pos2 = c2[pj_best].pos;
                po.sc1 = (short)sc1[pi_best]; po.sc2 = (short)sc2[pj_best]; po.strand1 = (uchar)c1[pi_best].strand; po.strand2 = (uchar)c2[pj_best].strand;
                po.ungapped1 = ug1[pi_best]; po.ungapped2 = ug2[pj_best];
            }
            po.tlen = best_tlen;
            int p_sub = max(sub_p_sc, max(38, unpaired_best));
            if (!rescued && pi_best == b1 && pj_best == b2) p_sub = max(sub_p_sc, 38);
            else if (rescued && ((b1 >= 0 && resc_tid == c1[b1].tid && abs(resc_pos1 - c1[b1].pos) <= 50) ||
                                 (b2 >= 0 && resc_tid == c2[b2].tid && abs(resc_pos2 - c2[b2].pos) <= 50))) p_sub = max(sub_p_sc, 38);
            uchar mq1 = 0, mq2 = 0;
            calc_pe_mapq(
                best_p_sc, p_sub, sub_p_sc, n_p_sub,
                po.sc1, s1_sub, n1_sub, rep1[pid], mocc1[pid],
                po.sc2, s2_sub, n2_sub, rep2[pid], mocc2[pid],
                rlen, mq1, mq2
            );
            po.mq1 = mq1; po.mq2 = mq2;
        } else {
            po.proper = 0;
            if (b1 >= 0 && s1_best >= 30) {
                po.tid1 = c1[b1].tid; po.pos1 = c1[b1].pos; po.sc1 = (short)s1_best;
                po.strand1 = (uchar)c1[b1].strand; po.ungapped1 = ug1[b1];
                po.mq1 = calc_se_mapq(s1_best, s1_sub, n1_sub, rep1[pid], mocc1[pid], rlen);
            }
            if (b2 >= 0 && s2_best >= 30) {
                po.tid2 = c2[b2].tid; po.pos2 = c2[b2].pos; po.sc2 = (short)s2_best;
                po.strand2 = (uchar)c2[b2].strand; po.ungapped2 = ug2[b2];
                po.mq2 = calc_se_mapq(s2_best, s2_sub, n2_sub, rep2[pid], mocc2[pid], rlen);
            }
        }
        out[pid] = po;
    }
}
