// STAR 2.7.11b MMP search on Metal: a port of shim/star_seed.cu (which follows
// crates/bmb-star/src/seed.rs), one thread per query; pure integer code.
// Differences:
//   - The packed SA and SAindex are read with aligned 64-bit loads instead of
//     eight byte loads. The launcher binds each array at the 8-byte boundary
//     below its first byte and passes the remainder as a bit offset.
//   - Pointers in bmb_star_index are bound as buffers; StarParams carries the rest.
#include <metal_stdlib>
using namespace metal;

#define GENOME_GUARD 200
#define SEED_INVALID (~0ul)  // BMB_STAR_SEED_INVALID

// bmb_star_seed_query
struct Query {
    ulong read_offset;
    ushort piece_start;
    ushort piece_len;
    ushort l_start;
    uchar dir_r;
};
static_assert(sizeof(Query) == 16, "C ABI layout changed");

// bmb_star_seed_hit
struct Hit {
    ulong sa_start;
    ulong sa_end;
    ushort max_len;
    uchar mult_overflow;
};
static_assert(sizeof(Hit) == 24, "C ABI layout changed");

// nm_star_params in bmb_metal.m
struct StarParams {
    ulong n_genome;
    ulong n_sa;
    ulong sa_word_bits;
    ulong sa_bit_mask;
    ulong sai_word_bits;
    ulong sai_bit_mask;
    ulong sai_nbases;
    ulong sai_n_mask;
    ulong g_strand_bit;
    ulong g_strand_mask;
    ulong seed_multimap_nmax;
    ulong reads_len;
    ulong sa_first_bit;
    ulong sai_first_bit;
};

struct Index {
    constant StarParams& p;
    constant ulong* sai_start;
    device const uchar* genome;  // at the leading guard
    device const ulong* sa;
    device const ulong* sai;
};

struct ReadPiece {
    device const uchar* start;
    bool forward;
};

struct Comparison {
    int matched;
    bool greater;
};

struct Endpoint {
    ulong sa;
    int matched;
};

struct SearchBound {
    Endpoint current;
    Endpoint prior;
    Endpoint older;

    void move_to(Endpoint next) thread {
        if (next.matched > current.matched) {
            older = prior;
            prior = current;
        }
        current = next;
    }
};

// The second word is loaded only when the entry reaches into it, so no load
// leaves the eight bytes STAR guarantees by more than their aligned words.
static inline ulong packed_get(device const ulong* words, ulong first_bit, ulong bits, ulong mask,
                               ulong i) {
    const ulong bit = first_bit + i * bits;
    const ulong at = bit >> 6;
    const uint shift = uint(bit & 63);
    ulong word = words[at] >> shift;
    if (shift + uint(bits) > 64) word |= words[at + 1] << (64 - shift);
    return word & mask;
}

static inline ulong sa_get(thread const Index& index, ulong i) {
    return packed_get(index.sa, index.p.sa_first_bit, index.p.sa_word_bits, index.p.sa_bit_mask, i);
}

static inline ulong sai_get(thread const Index& index, ulong i) {
    return packed_get(index.sai, index.p.sai_first_bit, index.p.sai_word_bits,
                      index.p.sai_bit_mask, i);
}

static Comparison compare_seq_to_genome(thread const Index& index, ReadPiece read, int n,
                                        int matched, ulong i_sa) {
    const ulong raw = sa_get(index, i_sa);
    const bool dir_g = (raw >> index.p.g_strand_bit) == 0;
    const ulong sa_str = raw & index.p.g_strand_mask;
    if (sa_str >= index.p.n_genome) return {-1, false};

    const ulong g = dir_g ? sa_str : index.p.n_genome - 1 - sa_str;
    device const uchar* suffix = index.genome + GENOME_GUARD + g;
    const ulong accessible = index.p.n_genome - sa_str + GENOME_GUARD;
    const int limit = ulong(n) < accessible ? n : int(accessible);
    const bool complement_read = read.forward != dir_g;
    const int read_step = read.forward ? 1 : -1;
    const int genome_step = dir_g ? 1 : -1;
    for (int i = matched; i < limit; ++i) {
        const uchar r = read.start[read_step * i];
        const uchar sb = complement_read && r < 4 ? uchar(3 - r) : r;
        const uchar gb = suffix[genome_step * i];
        if (sb != gb) {
            return {i, dir_g ? sb > gb : !(sb > gb || gb > 3)};
        }
    }
    if (n > limit) return {-1, false};
    return {n, false};
}

static inline ulong median_rank(ulong a, ulong b) {
    return a / 2 + b / 2 + (a % 2 + b % 2) / 2;
}

static ulong find_mult_range(thread const Index& index, ReadPiece read, Endpoint best,
                             SearchBound bound) {
    Endpoint inside = bound.prior;
    Endpoint outside = bound.older;
    if (bound.current.matched < best.matched) {
        inside = best;
        outside = bound.current;
    } else if (bound.prior.matched < bound.current.matched) {
        inside = bound.current;
        outside = bound.prior;
    }

    while ((inside.sa > outside.sa ? inside.sa - outside.sa : outside.sa - inside.sa) > 1) {
        const ulong mid = median_rank(inside.sa, outside.sa);
        const int len =
            compare_seq_to_genome(index, read, best.matched, outside.matched, mid).matched;
        if (len < 0) return SEED_INVALID;
        if (len == best.matched) {
            inside.sa = mid;
        } else {
            outside = {mid, len};
        }
    }
    return inside.sa;
}

// Encoded in sa_end for an invalid hit. Keep in sync with src/star.rs.
enum Invalid : ulong {
    ReadBounds = 1,
    BaseCode = 2,
    AbsentPrefix = 3,
    SaBounds = 4,
    GenomeBounds = 5,
};

static inline Hit invalid_hit(Invalid reason) {
    return {SEED_INVALID, ulong(reason), 0, 0};
}

static inline Hit make_hit(ulong first, ulong last, int len) {
    return {first, last, ushort(len), 0};
}

static Hit max_mappable_length(thread const Index& index, ReadPiece read, int n, int init_len,
                               ulong low, ulong high) {
    const Endpoint lo = {low, compare_seq_to_genome(index, read, n, init_len, low).matched};
    const Endpoint hi = {high, compare_seq_to_genome(index, read, n, init_len, high).matched};
    if (lo.matched < 0 || hi.matched < 0) return invalid_hit(GenomeBounds);
    SearchBound left = {lo, lo, lo};
    SearchBound right = {hi, hi, hi};

    Endpoint best = lo;
    while (left.current.sa + 1 < right.current.sa) {
        const int matched = min(left.current.matched, right.current.matched);
        const ulong mid = median_rank(left.current.sa, right.current.sa);
        const Comparison cmp = compare_seq_to_genome(index, read, n, matched, mid);
        if (cmp.matched < 0) return invalid_hit(GenomeBounds);
        best = {mid, cmp.matched};
        if (cmp.matched == n) break;
        if (cmp.greater) {
            left.move_to(best);
        } else {
            right.move_to(best);
        }
    }
    if (best.matched < n) {
        // The CPU chooses the right endpoint on equal match lengths.
        best = left.current.matched > right.current.matched ? left.current : right.current;
    }

    const ulong first = find_mult_range(index, read, best, left);
    const ulong last = find_mult_range(index, read, best, right);
    // Either endpoint can be the sentinel from a failed genome comparison.
    if (first >= index.p.n_sa || last >= index.p.n_sa) return invalid_hit(GenomeBounds);
    return make_hit(first, last, best.matched);
}

static Hit mmp_search(thread const Index& index, device const uchar* reads, Query query) {
    if (query.dir_r > 1) return invalid_hit(ReadBounds);
    if (query.piece_len == 0) return make_hit(0, index.p.n_sa - 1, 0);

    const bool forward = query.dir_r != 0;
    const int n = query.piece_len;
    const int s = query.piece_start;
    if (query.read_offset > index.p.reads_len) return invalid_hit(ReadBounds);
    const ulong available = index.p.reads_len - query.read_offset;
    if (forward ? ulong(s + n) > available : (ulong(s) >= available || n > s + 1)) {
        return invalid_hit(ReadBounds);
    }
    const ReadPiece read = {reads + query.read_offset + s, forward};

    const int l_max = index.p.sai_nbases < ulong(n) ? int(index.p.sai_nbases) : n;
    ulong prefix = 0;
    for (int i = 0; i < l_max; ++i) {
        const uchar base = read.start[forward ? i : -i];
        if (base > 3) return invalid_hit(BaseCode);
        prefix = (prefix << 2) + ulong(forward ? base : 3 - base);
    }

    const ulong absent = 1ul << (index.p.g_strand_bit + 2);
    int lind = l_max;
    ulong i_sa1 = 0;
    ulong entry = 0;
    while (lind > 0) {
        entry = index.sai_start[lind - 1] + prefix;
        i_sa1 = sai_get(index, entry);
        if ((i_sa1 & absent) == 0) break;
        --lind;
        prefix >>= 2;
    }
    // If every prefix is absent, the CPU would use the still-flagged SAi value
    // as an SA subscript. Report an unevaluable query before accessing SA.
    if (l_max != 0 && lind == 0) return invalid_hit(AbsentPrefix);

    ulong i_sa2 = index.p.n_sa - 1;
    bool upper_good = false;
    if (lind > 0 && entry + 1 < index.sai_start[lind]) {
        const ulong next = sai_get(index, entry + 1);
        if ((next & absent) == 0) {
            const ulong bound = next & index.p.sai_n_mask;
            if (bound == 0) return invalid_hit(SaBounds);
            i_sa2 = bound - 1;
            upper_good = true;
        }
    }

    const ulong low = i_sa1 & index.p.sai_n_mask;
    // As in star_seed.cu: a junction index can give reversed bounds, which
    // STAR still turns into a hit with an unsigned multiplicity.
    if (low >= index.p.n_sa || i_sa2 >= index.p.n_sa) return invalid_hit(SaBounds);
    const bool clean_range = upper_good && i_sa1 == low;
    if (clean_range && ulong(lind) < index.p.sai_nbases) {
        return make_hit(i_sa1, i_sa2, lind);
    }
    if (clean_range && i_sa1 == i_sa2) {
        const int len = compare_seq_to_genome(index, read, n, lind, i_sa1).matched;
        return len < 0 ? invalid_hit(GenomeBounds) : make_hit(i_sa1, i_sa1, len);
    }
    return max_mappable_length(index, read, n, clean_range ? lind : 0, low, i_sa2);
}

kernel void star_seed(constant StarParams& params [[buffer(0)]],
                      constant ulong* sai_start [[buffer(1)]],
                      device const uchar* genome [[buffer(2)]],
                      device const ulong* sa [[buffer(3)]],
                      device const ulong* sai [[buffer(4)]],
                      device const uchar* reads [[buffer(5)]],
                      device const Query* queries [[buffer(6)]],
                      device Hit* out [[buffer(7)]],
                      uint i [[thread_position_in_grid]]) {
    const Index index = {params, sai_start, genome, sa, sai};
    Hit result = mmp_search(index, reads, queries[i]);
    if (result.sa_start != SEED_INVALID) {
        result.mult_overflow = result.sa_end - result.sa_start + 1 > params.seed_multimap_nmax;
    }
    out[i] = result;
}
