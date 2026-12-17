// Shared CUDA and Metal minimizer extraction, repeat admission, and alignment scoring.
#ifdef __METAL_VERSION__
#define DV_INLINE static inline
#define DV_GLOBAL device
#define DV_GROUP threadgroup
#define DV_LOCAL thread
using SeedLocus = DvLocus;
#else
#define DV_INLINE static __device__ inline
#define DV_GLOBAL
#define DV_GROUP
#define DV_LOCAL
using SeedLocus = bmb_dv_locus;
#endif

enum { DV_K2 = 51, DV_W2 = 7, DV_MAX_MIN2 = 36 };

#ifdef __METAL_VERSION__
#define DV_WARP_SYNC() simdgroup_barrier(mem_flags::mem_threadgroup)
DV_INLINE uint32_t seed_ballot(bool predicate) { return uint32_t(simd_vote::vote_t(simd_ballot(predicate))); }
DV_INLINE int seed_popcount(uint32_t bits) { return popcount(bits); }
DV_INLINE int dv_first(uint32_t mask) { return ctz(mask); }
#else
#define DV_WARP_SYNC() __syncwarp()
DV_INLINE uint32_t seed_ballot(bool predicate) { return __ballot_sync(0xffffffff, predicate); }
DV_INLINE int seed_popcount(uint32_t bits) { return __popc(bits); }
DV_INLINE int dv_first(uint32_t mask) { return __ffs(mask) - 1; }
#endif

// Mask of lanes proposing the same table slot. Ignored lanes are
// filtered by the caller. Metal ballot bitplanes encode the 8-bit slot.
DV_INLINE uint32_t slot_peers(uint32_t slot) {
#ifdef __METAL_VERSION__
    uint32_t peers = 0xffffffffu;
    #pragma unroll
    for (int b = 0; b < 8; ++b) {
        bool bit = (slot & (1u << b)) != 0;
        uint32_t plane = seed_ballot(bit);
        peers &= bit ? plane : ~plane;
    }
    return peers;
#else
    return __match_any_sync(0xffffffff, slot);
#endif
}

// Each warp owns one table. The first 48 probes and the 220-key admission
// limit are part of seeding semantics, including the overflow flag.
struct SeedTable {
    uint64_t keys[256], hit_keys[32];
    int32_t positions[256], diagonals[32];
    uint8_t counts[256], unique_counts[256], first_seed[256], occupied[220], probes[32];
    uint32_t used, strong, overflow;
};

DV_INLINE uint32_t seed_bucket(uint64_t key) {
    return uint32_t(key ^ (key >> 13) ^ (key >> 27)) & 255;
}

DV_INLINE void admit_seed_wave(DV_GROUP SeedTable& tab, int lane, bool active,
                               uint64_t key, int diag, int order, bool singles) {
    const uint32_t old_used = tab.used;
    uint32_t slot = 0;
    bool rejected = false, vacant = false;
    if (active) {
        tab.hit_keys[lane] = key;
        tab.diagonals[lane] = diag;
        int probe = 0;
        uint32_t bucket = seed_bucket(key);
        for (; probe < 48; ++probe) {
            slot = (bucket + probe) & 255;
            uint64_t current = tab.keys[slot];
            if (current == key) break;
            if (current == ~uint64_t(0)) { vacant = true; break; }
        }
        rejected = probe == 48 || (vacant && old_used == 220);
        tab.probes[lane] = uint8_t(probe);
    }
    DV_WARP_SYNC();
    uint32_t pending = seed_ballot(active && !rejected);
    uint32_t dropped = seed_ballot(rejected);
    uint32_t new_hits = seed_ballot(active && !rejected && vacant);
    uint32_t peers = slot_peers(slot) & pending;
    uint32_t bit = 1u << lane;
    bool leader = (pending & bit) && !(peers & (bit - 1));
    uint32_t new_leaders = seed_ballot(leader && vacant);
    bool same_key = true;
    int min_diag = diag;
    if (leader) {
        for (uint32_t rest = peers & ~bit; rest; rest &= rest - 1) {
            int other = dv_first(rest);
            min_diag = min(min_diag, tab.diagonals[other]);
            same_key &= key == tab.hit_keys[other];
        }
    }

    // Inserting distinct keys at distinct empty slots commutes if all fit.
    // Otherwise replay new hits in posting order from the first empty slot
    // each lane saw. All earlier probes still contain the original keys.
    bool parallel = !seed_ballot(leader && vacant && !same_key)
                 && old_used + seed_popcount(new_leaders) <= 220;
    bool strong = false;
    if (leader && (!vacant || parallel)) {
        uint32_t hits = seed_popcount(peers);
        if (vacant) {
            tab.keys[slot] = key;
            tab.first_seed[slot] = uint8_t(singles ? order + lane : order);
            tab.positions[slot] = singles ? diag : min_diag;
            tab.occupied[old_used + seed_popcount(new_leaders & (bit - 1))] = uint8_t(slot);
            tab.counts[slot] = uint8_t(hits);
            tab.unique_counts[slot] = singles ? uint8_t(hits) : 0;
        } else {
            if (!singles && tab.first_seed[slot] == order)
                tab.positions[slot] = min(tab.positions[slot], min_diag);
            tab.counts[slot] = uint8_t(min(255u, uint32_t(tab.counts[slot]) + hits));
            if (singles) tab.unique_counts[slot] += uint8_t(hits);
        }
        strong = tab.counts[slot] >= 12;
    }
    uint32_t strong_lanes = seed_ballot(strong);
    if (lane == 0) {
        if (parallel) tab.used = old_used + seed_popcount(new_leaders);
        if (strong_lanes) tab.strong = 1;
        if (dropped) tab.overflow = 1;
        for (uint32_t rest = parallel ? 0 : new_hits; rest; rest &= rest - 1) {
            int hit = dv_first(rest);
            uint64_t bk = tab.hit_keys[hit];
            int seed_order = singles ? order + hit : order;
            uint32_t bucket = seed_bucket(bk);
            bool placed = false;
            for (int probe = tab.probes[hit]; probe < 48; ++probe) {
                uint32_t sl = (bucket + probe) & 255;
                if (tab.keys[sl] == bk) {
                    if (tab.first_seed[sl] == seed_order)
                        tab.positions[sl] = min(tab.positions[sl], tab.diagonals[hit]);
                    tab.counts[sl] = uint8_t(min(255u, uint32_t(tab.counts[sl]) + 1));
                    if (singles) ++tab.unique_counts[sl]; // At most DV_MAX_MIN.
                    if (tab.counts[sl] >= 12) tab.strong = 1;
                    placed = true;
                    break;
                }
                if (tab.keys[sl] == ~uint64_t(0)) {
                    if (tab.used == 220) break;
                    tab.keys[sl] = bk;
                    tab.positions[sl] = tab.diagonals[hit];
                    tab.first_seed[sl] = uint8_t(seed_order);
                    tab.occupied[tab.used++] = uint8_t(sl);
                    tab.counts[sl] = 1;
                    tab.unique_counts[sl] = uint8_t(singles);
                    placed = true;
                    break;
                }
            }
            if (!placed) tab.overflow = 1;
        }
    }
    DV_WARP_SYNC();
}

// Lanes build adjacent runs of at most five k-mers each. Window minima and
// stable compaction then use one lane per window. The serial 21-mer ring has
// a history-dependent tie rule. Resolve tied windows in their original order.
template<bool K51>
DV_INLINE int extract_cooperative(DV_GLOBAL const uint8_t* seq, int len, int lane,
                                  DV_GROUP uint64_t* hashes, DV_GROUP uint64_t* keys,
                                  DV_GROUP uint8_t* strands, DV_GROUP int32_t* winners,
                                  DV_GROUP uint64_t* out, DV_GROUP uint16_t* pos,
                                  DV_GROUP uint8_t* strand) {
    constexpr int K = K51 ? DV_K2 : DV_K, W = K51 ? DV_W2 : DV_W;
    constexpr int cap = K51 ? DV_MAX_MIN2 : DV_MAX_MIN;
    int kmers = len - K + 1, windows = kmers - W + 1;
    if (windows <= 0) return 0;
    int per_lane = (kmers + 31) / 32;
    int first = lane * per_lane, limit = min(kmers, first + per_lane);
    uint64_t fh = 0, fl = 0, rh = 0, rl = 0;
    int valid = 0;
    for (int j = first; first < limit && j < limit + K - 1; ++j) {
        uint8_t b = seq[j];
        valid = b < 4 ? valid + 1 : 0;
        b &= 3;
        if (K51) {
            fh = ((fh << 2) | (fl >> 62)) & ((uint64_t(1) << 38) - 1);
            rl = (rl >> 2) | (rh << 62);
            rh = (rh >> 2) | (uint64_t(3 - b) << 36);
        } else {
            rl = (rl >> 2) | (uint64_t(3 - b) << 40);
        }
        fl = (fl << 2) | b;
        if (!K51) fl &= DV_KMASK;
        int k = j + 1 - K;
        if (k < first) continue;
        bool reverse = fh > rh || (fh == rh && fl > rl);
        uint64_t lo = reverse ? rl : fl;
        if (!K51) keys[k] = lo;
        hashes[k] = K51 ? dv_mix64(lo ^ dv_mix64(reverse ? rh : fh)) : dv_hash64(lo);
        strands[k] = valid < K ? 2 : uint8_t(reverse);
    }
    DV_WARP_SYNC();
    bool tied_minimum = false;
    for (int start = lane; start < windows; start += 32) {
        int best = start;
        bool tied = false, valid_window = true;
        #pragma unroll
        for (int j = 0; j < W; ++j) {
            int k = start + j;
            valid_window &= strands[k] < 2;
            if (hashes[k] < hashes[best]) { best = k; tied = false; }
            else if (j && hashes[k] == hashes[best]) tied = true;
        }
        winners[start] = valid_window ? (!K51 && tied ? -2 - best : best) : -1;
        tied_minimum |= valid_window && tied;
    }
    DV_WARP_SYNC();
    if (!K51 && seed_ballot(tied_minimum)) {
        if (lane != 0) return 0;
        int write_slot = 0, previous = -1, count = 0;
        for (int k = 0; k < kmers; ++k) {
            if (strands[k] >= 2) { previous = -1; continue; }
            int start = k + 1 - W;
            if (start >= 0) {
                int best = winners[start];
                if (best < -1) {
                    best = -2 - best;
                    if (previous >= start && hashes[previous] == hashes[best]) best = previous;
                    else {
                        // A rescan starts at physical ring slot zero. write_slot
                        // persists across ambiguous bases in the reference extractor.
                        for (int j = k - write_slot; j <= k; ++j) {
                            if (hashes[j] == hashes[best]) { best = j; break; }
                        }
                    }
                }
                if (best >= 0 && best != previous) {
                    out[count] = keys[best];
                    pos[count] = uint16_t(best);
                    strand[count++] = strands[best];
                    if (count == cap) break;
                }
                previous = best;
            }
            write_slot = write_slot + 1 == W ? 0 : write_slot + 1;
        }
        return count;
    }
    int count = 0;
    for (int base = 0; base < windows && count < cap; base += 32) {
        int j = base + lane;
        int best = j < windows ? winners[j] : -1;
        bool emit = best >= 0 && (j == 0 || best != winners[j - 1]);
        uint32_t mask = seed_ballot(emit);
        int dst = count + seed_popcount(mask & ((uint32_t(1) << lane) - 1));
        if (emit && dst < cap) {
            out[dst] = K51 ? hashes[best] : keys[best];
            pos[dst] = uint16_t(best);
            strand[dst] = strands[best];
        }
        count += seed_popcount(mask);
    }
    return min(count, cap);
}
#undef DV_WARP_SYNC

DV_INLINE bool moved(DV_GLOBAL const SeedLocus* c, int a, int b) {
    return c[a].tid != c[b].tid || c[a].strand != c[b].strand || abs(c[a].pos - c[b].pos) > 50;
}

DV_INLINE int winning_sub(DV_GLOBAL const SeedLocus* c, int win, int best, bool tied,
                          int score, int best_score, int sub) {
    if (win < 0 || tied) return score;
    return best >= 0 && moved(c, win, best) ? best_score : sub;
}

// Return true only for a Tier-1 read that needs to enter the compacted queue.
template<bool K51>
DV_INLINE bool finish_repeat_seeds(DV_LOCAL SeedLocus* top, DV_GLOBAL SeedLocus* output,
                                   DV_GLOBAL uint8_t* rep, DV_GLOBAL uint8_t* min_occ,
                                   int n_min, int n_valid, int n_rep, uint8_t rarest,
                                   bool overflow) {
    if (K51) {
        if (!n_valid) return false;
        int kept = 0;
        while (kept < DV_TOPK && top[kept].score) ++kept;
        const int n_long = kept;
        for (int i = 0; i < DV_TOPK && output[i].score; ++i) {
            SeedLocus locus = output[i];
            int j = 0;
            while (j < kept) {
                if (locus.tid == top[j].tid && locus.strand == top[j].strand &&
                    abs(locus.pos - top[j].pos) <= 50) break;
                ++j;
            }
            if (j < n_long) top[j].pad = max(top[j].pad, locus.pad);
            else if (j == kept && kept < DV_TOPK) top[kept++] = locus;
        }
        int raw = 100 * n_rep / (n_valid + n_rep);
        int old = *rep & 0x7f;
        if (raw < old || (raw == old && rarest < *min_occ)) {
            *rep = uint8_t(raw | (overflow ? 0x80 : 0));
        }
        *min_occ = min(*min_occ, rarest);
    } else {
        int raw = n_min ? 100 * n_rep / n_min : 100;
        *rep = uint8_t(raw | (overflow ? 0x80 : 0));
        *min_occ = rarest;
    }
    for (int t = 0; t < DV_TOPK; ++t) output[t] = top[t];
    return !K51 && ((*rep & 0x7f) >= 40 || rarest > DV_TOPK ||
                    (overflow && top[0].pad < 2));
}
// One affine-gap DP row spans 2*B+1 reference bases. Advancing a query
// row drops its leftmost base and introduces one at the right. Keep the band
// in registers and distinguish an ambiguous base (4) from off-contig (5).
template<int B>
DV_INLINE int dv_banded_score(DV_GLOBAL const uint8_t* raw, int rlen, uint8_t rev,
                              DV_GLOBAL const uint8_t* ref, int clen, int pos) {
    constexpr int BW = 2 * B + 1, NEG = -15000;
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 900
    // Native-width state lets DPX fuse the three-way maximum without
    // narrowing and sign-extending the score at each cell.
    using Score = int;
#else
    using Score = int16_t;
#endif
    Score H[BW], E[BW];
    uint8_t window[BW];
    const bool interior = pos >= B && pos <= clen - rlen - B;
    #pragma unroll
    for (int d = 0; d < BW; ++d) {
        H[d] = 0;
        E[d] = NEG;
        if (d < BW - 1) {
            int64_t j = int64_t(pos) - B + d;
            window[d] = interior || (j >= 0 && j < clen) ? min(ref[j], uint8_t(4)) : 5;
        }
    }
    int best_local = 0;
    for (int i = 0; i < rlen; ++i) {
        int64_t j = int64_t(pos) + i + B;
        window[BW - 1] = interior || (j >= 0 && j < clen) ? min(ref[j], uint8_t(4)) : 5;
        uint8_t qb = oriented_base(raw, rlen, i, rev);
        Score F = NEG;
        #pragma unroll
        for (int d = 0; d < BW; ++d) {
            uint8_t rb = window[d];
            if (d + 1 < BW) window[d] = window[d + 1];
            int sub = rb == 5 ? -4 : qb >= 4 || rb == 4 ? -1 : qb == rb ? 1 : -4;
            int ins = d + 1 < BW ? max(H[d + 1] - 7, E[d + 1] - 1) : NEG;
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 900
            int h = __vimax3_s32(H[d] + sub, ins, max(-5, F));
#else
            int h = max(-5, max(H[d] + sub, max(ins, int(F))));
#endif
            H[d] = Score(h);
            E[d] = Score(ins);
            F = Score(max(h - 7, F - 1));
            best_local = max(best_local, h);
        }
    }
    int clipped = 0;
    #pragma unroll
    for (int d = 0; d < BW; ++d) clipped = max(clipped, int(H[d]));
    return max(clipped, best_local - 5);
}

struct RescueSeeds {
    uint32_t keys[12];
    uint8_t offsets[12];
    uint64_t low, high, middle;
    int count;
};

DV_INLINE void prepare_rescue_seeds(DV_LOCAL RescueSeeds& seeds,
                                    DV_GLOBAL const uint8_t* raw, int rlen, uint8_t rev) {
    seeds.low = seeds.high = seeds.middle = 0;
    seeds.count = 0;
    int stride = max(1, (rlen - 19) / 12);
    for (int t = 0; t < 12; ++t) {
        int off = 4 + t * stride;
        if (off + 11 > rlen) break;
        uint32_t key = 0;
        bool valid = true;
        for (int j = 0; j < 11; ++j) {
            uint8_t b = oriented_base(raw, rlen, off + j, rev);
            if (b >= 4) { valid = false; break; }
            key = (key << 2) | b;
        }
        if (!valid) continue;
        seeds.keys[seeds.count] = key;
        seeds.offsets[seeds.count++] = uint8_t(off);
        uint64_t bit = uint64_t(1) << (key & 63);
        if (key & 64) seeds.high |= bit;
        else seeds.low |= bit;
        seeds.middle |= uint64_t(1) << ((key >> 7) & 63);
    }
}
#ifdef __METAL_VERSION__
DV_INLINE int dv_lane_up(int x) { return simd_shuffle_up(x, 1); }
DV_INLINE int dv_lane_down(int x) { return simd_shuffle_down(x, 1); }
DV_INLINE int dv_lane_get(int x, int lane) { return simd_broadcast(x, uint16_t(lane)); }
DV_INLINE int dv_sum(int x) { return simd_sum(x); }
DV_INLINE int dv_max(int x) { return simd_max(x); }
#else
DV_INLINE int dv_lane_up(int x) { return __shfl_up_sync(0xffffffff, x, 1); }
DV_INLINE int dv_lane_down(int x) { return __shfl_down_sync(0xffffffff, x, 1); }
DV_INLINE int dv_lane_get(int x, int lane) { return __shfl_sync(0xffffffff, x, lane); }
DV_INLINE int dv_sum(int x) { return __reduce_add_sync(0xffffffff, x); }
DV_INLINE int dv_max(int x) { return __reduce_max_sync(0xffffffff, x); }
#endif

// Along anti-diagonal t=2*i+d the match predecessor is on t-2, and
// both affine gap predecessors are on t-1. Each lane owns adjacent bands.
template<int N> struct DvHalfBand { int h[N], e[N], f[N]; };

template<int B, int Parity, int N>
DV_INLINE void dv_wave_step(DV_LOCAL DvHalfBand<N>& curr, DV_LOCAL const DvHalfBand<N>& prev,
                            uint32_t qbases, uint32_t rbases, int len,
                            int tick, int lane, DV_LOCAL int& best) {
    constexpr int NEG = -15000;
    // Only the resulting gap crosses the lane boundary. Combine the
    // open and extend alternatives before the shuffle.
    int edge = Parity ? dv_lane_down(max(prev.h[0] - 7, prev.e[0] - 1))
                      : dv_lane_up(max(prev.h[N-1] - 7, prev.f[N-1] - 1));
    #pragma unroll
    for (int k = 0; k < N; ++k) {
        int col = lane * N + k, d = col * 2 + Parity;
        int i = tick - col;
        int h = NEG, e = NEG, f = NEG;
        if (d <= 2 * B && i >= 0 && i < len) {
            int qb = (qbases >> (8*k)) & 255, rb = (rbases >> (8*(k + Parity))) & 255;
            int sub = rb == 5 ? -4 : qb >= 4 || rb == 4 ? -1 : qb == rb ? 1 : -4;
            if (d < 2 * B) {
                int up = k + Parity;
                e = up < N ? max(prev.h[up] - 7, prev.e[up] - 1) : edge;
            }
            if (d > 0) {
                int left = k + Parity - 1;
                f = left >= 0 ? max(prev.h[left] - 7, prev.f[left] - 1) : edge;
            }
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 900
            h = __vimax3_s32(curr.h[k] + sub, e, max(-5, f));
#else
            h = max(-5, max(curr.h[k] + sub, max(e, f)));
#endif
            best = max(best, i == len - 1 ? h : h - 5);
        } else if (i < 0) h = 0;
        curr.h[k] = h; curr.e[k] = e; curr.f[k] = f;
    }
}

template<int B>
DV_INLINE int dv_wave_score(DV_GLOBAL const uint8_t* raw, int len, uint8_t rev,
                            DV_GLOBAL const uint8_t* ref, int clen, int pos, int lane) {
    constexpr int N = (2 * B + 64) / 64;
    DvHalfBand<N> even = {}, odd = {};
    for (int k = 0; k < N; ++k) even.e[k] = odd.e[k] = even.f[k] = odd.f[k] = -15000;
    int64_t start = int64_t(pos) + lane * N - B;
    uint32_t rbases = 0;
    for (int k = 0; k < N; ++k) {
        int64_t j = start + k;
        uint32_t rb = (j >= 0 && j < clen) ? min(ref[j], uint8_t(4)) : 5;
        rbases |= rb << (8 * (k + 1));
    }
    uint32_t qbases = 0;
    int best = 0;
    for (int tick = 0; tick < len + B; ++tick) {
        int i = tick - lane * N;
        uint8_t q = unsigned(i) < unsigned(len) ? oriented_base(raw, len, i, rev) : 4;
        qbases = (qbases << 8) | q;
        int64_t j = start + N + tick;
        // Inactive lanes and the last partial anti-diagonals can extend
        // beyond the actual band, including on an otherwise interior alignment.
        uint32_t rb = (j >= 0 && j < clen) ? min(ref[j], uint8_t(4)) : 5;
        rbases = (rbases >> 8) | (rb << (8 * N));
        dv_wave_step<B,0>(even, odd, qbases, rbases, len, tick, lane, best);
        dv_wave_step<B,1>(odd, even, qbases, rbases, len, tick, lane, best);
    }
    return dv_max(best);
}

DV_INLINE int dv_wave_narrow(DV_GLOBAL const uint8_t* raw, int len, uint8_t rev,
                             DV_GLOBAL const uint8_t* ref, int clen, int pos,
                             DV_LOCAL uint8_t& ug, int lane) {
    ug = 0;
    if (pos >= 0 && pos <= clen - len) {
        int penalty = 0, mm = 0;
        bool terminal = false;
        for (int i = lane; i < len; i += 32) {
            uint8_t q = oriented_base(raw, len, i, rev), r = ref[pos+i];
            if (q >= 4 || r >= 4 || q != r) {
                ++mm;
                penalty += q >= 4 || r >= 4 ? 2 : 5;
                terminal |= i < 2 || i >= len - 2;
            }
        }
        if (dv_sum(mm) <= 2 && !seed_ballot(terminal)) {
            ug = 1;
            return len - dv_sum(penalty);
        }
    }
    return dv_wave_score<16>(raw, len, rev, ref, clen, pos, lane);
}

#undef DV_INLINE
#undef DV_GLOBAL
#undef DV_GROUP
#undef DV_LOCAL
