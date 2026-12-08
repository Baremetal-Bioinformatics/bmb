// STAR 2.7.11b MMP search, following crates/nomics-star/src/seed.rs.
#include "ticket.cuh"
#include "host_map.cuh"

namespace {

constexpr int GENOME_GUARD = 200;
constexpr uint32_t THREADS = 128;

static_assert(sizeof(nomics_star_seed_query) == 16);
static_assert(offsetof(nomics_star_seed_query, dir_r) == 14);
static_assert(sizeof(nomics_star_seed_hit) == 24);
static_assert(offsetof(nomics_star_seed_hit, mult_overflow) == 18);

struct ReadPiece {
    const uint8_t* start;
    bool forward;
};

struct Comparison {
    int matched;
    bool greater;
};

struct Endpoint {
    uint64_t sa;
    int matched;
};

struct SearchBound {
    Endpoint current;
    Endpoint prior;
    Endpoint older;

    __device__ void move_to(Endpoint next) {
        if (next.matched > current.matched) {
            older = prior;
            prior = current;
        }
        current = next;
    }
};

__device__ uint64_t packed_get(const uint8_t* data, uint64_t bits, uint64_t mask, uint64_t i) {
    const uint64_t bit = i * bits;
    const uint8_t* bytes = data + (bit >> 3);
    // STAR guarantees eight accessible bytes from the start of each word.
    // The active SA can be tail-aligned at any byte, including after SJDB insertion.
    uint64_t word = 0;
#pragma unroll
    for (int j = 0; j < 8; ++j) {
        word |= uint64_t(bytes[j]) << (8 * j);
    }
    return (word >> (bit & 7)) & mask;
}

__device__ Comparison compare_seq_to_genome(const nomics_star_index& index, ReadPiece read,
                                            int n, int matched, uint64_t i_sa) {
    const uint64_t raw = packed_get(index.sa_data, index.sa_word_bits, index.sa_bit_mask, i_sa);
    const bool dir_g = (raw >> index.g_strand_bit) == 0;
    const uint64_t sa_str = raw & index.g_strand_mask;
    if (sa_str >= index.n_genome) return {-1, false};

    const uint64_t g = dir_g ? sa_str : index.n_genome - 1 - sa_str;
    const uint8_t* suffix = index.genome + GENOME_GUARD + g;
    const uint64_t accessible = index.n_genome - sa_str + GENOME_GUARD;
    const int limit = uint64_t(n) < accessible ? n : int(accessible);
    const bool complement_read = read.forward != dir_g;
    for (int i = matched; i < limit; ++i) {
        const uint8_t r = read.start[read.forward ? i : -i];
        const uint8_t sb = complement_read && r < 4 ? 3 - r : r;
        const uint8_t gb = suffix[dir_g ? i : -i];
        if (sb != gb) {
            return {i, dir_g ? sb > gb : !(sb > gb || gb > 3)};
        }
    }
    if (n > limit) return {-1, false};
    return {n, false};
}

__device__ uint64_t median(uint64_t a, uint64_t b) {
    return a / 2 + b / 2 + (a % 2 + b % 2) / 2;
}

__device__ uint64_t find_mult_range(const nomics_star_index& index, ReadPiece read,
                                    Endpoint best, SearchBound bound) {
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
        const uint64_t mid = median(inside.sa, outside.sa);
        const int len = compare_seq_to_genome(index, read, best.matched, outside.matched, mid).matched;
        if (len < 0) return NOMICS_STAR_SEED_INVALID;
        if (len == best.matched) {
            inside.sa = mid;
        } else {
            outside = {mid, len};
        }
    }
    return inside.sa;
}

enum class Invalid : uint64_t {
    // Encoded in sa_end for an invalid hit. Keep in sync with src/star.rs.
    ReadBounds = 1,
    BaseCode = 2,
    AbsentPrefix = 3,
    SaBounds = 4,
    GenomeBounds = 5,
};

__device__ nomics_star_seed_hit invalid_hit(Invalid reason) {
    return {NOMICS_STAR_SEED_INVALID, uint64_t(reason), 0, 0};
}

__device__ nomics_star_seed_hit hit(uint64_t first, uint64_t last, int len) {
    return {first, last, uint16_t(len), 0};
}

__device__ __forceinline__ nomics_star_seed_hit max_mappable_length(const nomics_star_index& index,
                                                                   ReadPiece read, int n, int init_len,
                                                                   uint64_t low, uint64_t high) {
    const Endpoint lo{low, compare_seq_to_genome(index, read, n, init_len, low).matched};
    const Endpoint hi{high, compare_seq_to_genome(index, read, n, init_len, high).matched};
    if (lo.matched < 0 || hi.matched < 0) return invalid_hit(Invalid::GenomeBounds);
    SearchBound left{lo, lo, lo};
    SearchBound right{hi, hi, hi};

    Endpoint best = lo;
    while (left.current.sa + 1 < right.current.sa) {
        const int matched = left.current.matched < right.current.matched
                          ? left.current.matched : right.current.matched;
        const uint64_t mid = median(left.current.sa, right.current.sa);
        const Comparison cmp = compare_seq_to_genome(index, read, n, matched, mid);
        if (cmp.matched < 0) return invalid_hit(Invalid::GenomeBounds);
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

    const uint64_t first = find_mult_range(index, read, best, left);
    const uint64_t last = find_mult_range(index, read, best, right);
    // Either endpoint can be the sentinel from a failed genome comparison.
    if (first >= index.n_sa || last >= index.n_sa) return invalid_hit(Invalid::GenomeBounds);
    return hit(first, last, best.matched);
}

__device__ nomics_star_seed_hit mmp_search(const nomics_star_index& index,
                                          const uint8_t* reads, size_t reads_len,
                                          nomics_star_seed_query query) {
    if (query.dir_r > 1) return invalid_hit(Invalid::ReadBounds);
    if (query.piece_len == 0) return hit(0, index.n_sa - 1, 0);

    const bool forward = query.dir_r != 0;
    const int n = query.piece_len;
    const int s = query.piece_start;
    if (query.read_offset > reads_len) return invalid_hit(Invalid::ReadBounds);
    const size_t available = reads_len - query.read_offset;
    if (forward ? size_t(s + n) > available : (size_t(s) >= available || n > s + 1)) {
        return invalid_hit(Invalid::ReadBounds);
    }
    const ReadPiece read{reads + query.read_offset + s, forward};

    const int l_max = index.sai_nbases < uint64_t(n) ? int(index.sai_nbases) : n;
    uint64_t prefix = 0;
    for (int i = 0; i < l_max; ++i) {
        const uint8_t base = read.start[forward ? i : -i];
        if (base > 3) return invalid_hit(Invalid::BaseCode);
        prefix = (prefix << 2) + (forward ? base : 3 - base);
    }

    const uint64_t absent = uint64_t{1} << (index.g_strand_bit + 2);
    int lind = l_max;
    uint64_t i_sa1 = 0;
    uint64_t entry = 0;
    while (lind > 0) {
        entry = index.sai_start[lind - 1] + prefix;
        i_sa1 = packed_get(index.sai_data, index.sai_word_bits, index.sai_bit_mask, entry);
        if ((i_sa1 & absent) == 0) break;
        --lind;
        prefix >>= 2;
    }
    // If every prefix is absent, the CPU would use the still-flagged SAi value
    // as an SA subscript. Report an unevaluable query before accessing SA.
    if (l_max != 0 && lind == 0) return invalid_hit(Invalid::AbsentPrefix);

    uint64_t i_sa2 = index.n_sa - 1;
    bool upper_good = false;
    if (lind > 0 && entry + 1 < index.sai_start[lind]) {
        const uint64_t next = packed_get(index.sai_data, index.sai_word_bits, index.sai_bit_mask, entry + 1);
        if ((next & absent) == 0) {
            const uint64_t bound = next & index.sai_n_mask;
            if (bound == 0) return invalid_hit(Invalid::SaBounds);
            i_sa2 = bound - 1;
            upper_good = true;
        }
    }

    const uint64_t low = i_sa1 & index.sai_n_mask;
    // STAR's junction index can assign an all-A k-mer the rank of a suffix
    // interrupted by a spacer. The next k-mer can then have the same or an
    // earlier rank. STAR still computes the hit and its unsigned multiplicity.
    if (low >= index.n_sa || i_sa2 >= index.n_sa) return invalid_hit(Invalid::SaBounds);
    const bool clean_range = upper_good && i_sa1 == low;
    if (clean_range && uint64_t(lind) < index.sai_nbases) {
        return hit(i_sa1, i_sa2, lind);
    }
    if (clean_range && i_sa1 == i_sa2) {
        const int len = compare_seq_to_genome(index, read, n, lind, i_sa1).matched;
        return len < 0 ? invalid_hit(Invalid::GenomeBounds) : hit(i_sa1, i_sa1, len);
    }
    return max_mappable_length(index, read, n, clean_range ? lind : 0, low, i_sa2);
}

__global__ void star_seed_kernel(const __grid_constant__ nomics_star_index index,
                                 const uint8_t* reads, size_t reads_len,
                                 const nomics_star_seed_query* queries, uint32_t n,
                                 nomics_star_seed_hit* out) {
    const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    nomics_star_seed_hit result = mmp_search(index, reads, reads_len, queries[i]);
    if (result.sa_start != NOMICS_STAR_SEED_INVALID) {
        result.mult_overflow = result.sa_end - result.sa_start + 1 > index.seed_multimap_nmax;
    }
    out[i] = result;
}

}  // namespace

extern "C" int nomics_star_seed_search_launch(nomics_stream stream_handle,
                                              const nomics_star_index* index,
                                              const uint8_t* reads, size_t reads_len,
                                              const nomics_star_seed_query* queries, uint32_t n,
                                              nomics_star_seed_hit* out, nomics_ticket* ticket) {
    if (!ticket) return cudaErrorInvalidValue;
    *ticket = nullptr;
    if (n == 0) return cudaSuccess;
    if (!index || !reads || !queries || !out) return cudaErrorInvalidValue;

    cudaError_t e = cudaGetLastError();
    if (e != cudaSuccess) return e;
#ifndef NOMICS_HIP
    int device = 0, pageable = 0;
    e = cudaGetDevice(&device);
    if (e == cudaSuccess) e = cudaDeviceGetAttribute(&pageable, cudaDevAttrPageableMemoryAccess, device);
    if (e != cudaSuccess) return e;
    if (!pageable) return NM_UNSUPPORTED;
#endif
    if (NM_MAPS_HOST) {
        const size_t sa_bytes = ((index->n_sa - 1) * index->sa_word_bits >> 3) + 8;
        e = nm_map(index->genome, index->n_genome + 2 * GENOME_GUARD);
        if (e == cudaSuccess) e = nm_map(index->sa_data, sa_bytes);
        if (e == cudaSuccess) e = nm_map(index->sai_data, index->sai_length_byte);
        if (e == cudaSuccess) e = nm_map(index->sai_start, (index->sai_nbases + 1) * sizeof(uint64_t));
        if (e == cudaSuccess) e = nm_map(reads, reads_len);
        if (e == cudaSuccess) e = nm_map(queries, size_t(n) * sizeof(*queries));
        if (e == cudaSuccess) e = nm_map(out, size_t(n) * sizeof(*out));
        if (e != cudaSuccess) return e;
    }

    const cudaStream_t stream = (cudaStream_t)stream_handle;
    nomics_ticket_s* pending = nullptr;
    e = ticket_begin(stream, &pending);
    if (e != cudaSuccess) return e;
    const uint32_t blocks = (n - 1) / THREADS + 1;
    star_seed_kernel<<<blocks, THREADS, 0, stream>>>(*index, reads, reads_len, queries, n, out);
    return ticket_finish(pending, cudaGetLastError(), ticket);
}
