// C ABI shared by the CUDA shim (shim/*.cu), the Metal shim (shim/metal/) and
// the Rust bindings in src/lib.rs. Every function returns 0 on success; on
// failure a cudaError_t value (CUDA) or a 1001+ status (Metal, see
// shim/metal/bmb_metal.m).
#pragma once
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    char name[256];
    int major;
    int minor;
    int multiprocessors;
    int pageable_memory_access;  // GPU can dereference ordinary host pointers
    size_t total_global_mem;
    size_t max_buffer_bytes;  // largest single buffer the GPU can map (SIZE_MAX: no limit)
} bmb_device_info;

int bmb_device_info_get(int device, bmb_device_info* out);

// Sum `n` u64 words read in place from host memory `data` (no staging copy).
int bmb_sum_u64_in_place(const uint64_t* data, size_t n, uint64_t* out_sum, float* out_ms);

// ---- Streams and tickets (shim/stream.cu) ----
// Every `*_launch` entry point validates, enqueues its kernels on `stream`
// and returns a ticket; bmb_ticket_wait completes it. The buffers a launch
// reads or writes stay in use until its ticket is waited: the caller must not
// touch, reuse or free them before that. If a launch fails after enqueuing
// anything, it drains the stream before returning (no ticket), so on any
// error return the buffers are free again. A null ticket (nothing to launch,
// e.g. n == 0) is valid and waits as an immediate success.

// A cudaStream_t created with cudaStreamNonBlocking.
typedef void* bmb_stream;
// One launch's start and end events.
typedef struct bmb_ticket_s* bmb_ticket;

// priority 0: the least (default) priority; otherwise the greatest.
int bmb_stream_create(int priority, bmb_stream* out);
// Waits for the stream's work, then destroys it.
int bmb_stream_destroy(bmb_stream stream);
// Runs an empty kernel on the stream and waits, so the driver allocates the
// stream's context buffers now (from contiguous host memory on the GB10),
// before the index and prep fragment memory. A no-op where not needed.
int bmb_stream_warm(bmb_stream stream);
// Waits for the launch (its end event, so later launches on the same stream
// keep running), sets *out_ms (may be null) to the launch's GPU time, and
// frees the ticket. On error it first drains the launch's stream. Wait every
// ticket exactly once.
int bmb_ticket_wait(bmb_ticket ticket, float* out_ms);

// ---- Host buffer registration ----
// Long-lived host buffers that many launches read or write. The Metal shim
// wraps a registered range once (wrapping costs ~17 ms per GiB on an M4 Pro)
// and binds that wrapper for any launch pointer inside it; unregistered
// pointers are wrapped per launch. CUDA reads host memory in place, so both
// are no-ops there. [ptr, ptr + len) must be page aligned (HostBuf is).
// Unregister before freeing, and only after every launch that touched the
// range has been waited.
int bmb_host_register(const void* ptr, size_t len);
int bmb_host_unregister(const void* ptr);

// ---- Seed search (shim/seed.cu) ----

// bwa's BWT: header fields and the interleaved occurrence/base words,
// read in place from host memory.
typedef struct {
    uint64_t primary;
    uint64_t l2[5];
    uint64_t seq_len;
    const uint32_t* words;
} bmb_bwt;

// bwtintv_t: bi-interval x[0..3) and info = qbeg << 32 | qend.
typedef struct {
    uint64_t x[3];
    uint64_t info;
} bmb_intv;

#define BMB_KMER_MAX_K 13
typedef struct {
    uint32_t k;
    uint64_t level_offsets[BMB_KMER_MAX_K + 1];
    const uint64_t* intervals;  // three u64s per endpoint
} bmb_kmer_table;

#define BMB_SEED_MAX_LEN 256
#define BMB_SEED_OVERFLOW 0xffffffffu
#define BMB_SEED_WORK_64 64u
#define BMB_SEED_WORK_96 96u
#define BMB_SEED_WORK_128 128u
#define BMB_SEED_WORK_TWO_PASS 192u

// mem_collect_intv for `n` reads (2-bit codes, read r at seqs[offs[r]..+lens[r]]).
// Read r's sorted intervals go to out[r*cap ..], their count to out_n[r];
// BMB_SEED_OVERFLOW means "more than cap, or longer than
// BMB_SEED_MAX_LEN": recompute on the CPU. All pointers are host memory.
// `table` may be null. Work modes select a 64-, 96-, or 128-entry local list;
// TWO_PASS first runs 64 and retries only overflow reads with 128.
//
// `scratch` (may be null) holds the kernel's per-thread interval lists, one
// buffer per list size (index 0: 64, 1: 96, 2: 128), each at least
// bmb_seed_scratch_bytes(size) bytes, in host memory (huge pages) that no
// other code touches during the call; concurrent calls may share it. A null
// buffer for a size the mode uses selects the local-memory kernel instead
// (same output, about half the speed).
typedef struct {
    bmb_intv* lists[3];
    size_t bytes[3];
} bmb_seed_scratch;
int bmb_seed_scratch_bytes(uint32_t list_size, size_t* bytes);
//
// `bwt` and `table` are copied at launch, but the BWT words, the k-mer
// intervals, seqs/offs/lens, out/out_n and the scratch are read or written
// until the ticket is waited.
int bmb_seed_collect_launch(bmb_stream stream, const bmb_bwt* bwt,
                               const bmb_kmer_table* table, const uint8_t* seqs,
                               const uint64_t* offs, const uint32_t* lens, uint32_t n, uint32_t cap,
                               uint32_t work_mode, bmb_intv* out, uint32_t* out_n,
                               const bmb_seed_scratch* scratch, bmb_ticket* ticket);

// ---- STAR MMP seed search (shim/star_seed.cu) ----

typedef struct {
    const uint8_t* genome;  // includes the 200-byte guards at both ends
    const uint8_t* sa_data;  // first byte of the active PackedArray, even after a tail rebind
    const uint8_t* sai_data;
    const uint64_t* sai_start;
    uint64_t n_genome;      // excludes guards
    uint64_t n_sa;
    uint64_t sa_word_bits;
    uint64_t sa_bit_mask;
    uint64_t sai_word_bits;
    uint64_t sai_bit_mask;
    uint64_t sai_nbases;
    uint64_t sai_n_mask;    // clears the N flag
    size_t sai_length_byte;
    uint64_t g_strand_bit;
    uint64_t g_strand_mask; // clears the strand flag
    uint64_t seed_multimap_nmax;
} bmb_star_index;

typedef struct {
    uint64_t read_offset;
    uint16_t piece_start;
    uint16_t piece_len;
    uint16_t l_start;  // seed schedule stride, already reflected in piece_start
    uint8_t dir_r;     // 1: forward; 0: reverse complement, walking left from piece_start
} bmb_star_seed_query;

typedef struct {
    uint64_t sa_start;
    uint64_t sa_end;   // inclusive
    uint16_t max_len;
    uint8_t mult_overflow;  // interval cardinality exceeds seed_multimap_nmax
} bmb_star_seed_hit;

#define BMB_STAR_SEED_INVALID UINT64_MAX

// One wave, one thread per query. reads is flat Read1[0] data (one STAR base
// code per byte). The launcher copies index; its pointed-to storage, reads,
// queries and out must remain live until the ticket is waited. Supply valid
// STAR index metadata and backing extents. A query that cannot be evaluated
// safely returns BMB_STAR_SEED_INVALID in its hit's sa_start.
int bmb_star_seed_search_launch(bmb_stream stream, const bmb_star_index* index,
                                  const uint8_t* reads, size_t reads_len,
                                  const bmb_star_seed_query* queries, uint32_t n,
                                  bmb_star_seed_hit* out, bmb_ticket* ticket);

// ---- PairHMM experiment (shim/pairhmm.cu) ----

#define BMB_PAIRHMM_ROW_PARAMS 7
#define BMB_PAIRHMM_MAX_READ_LEN 160

// Base offsets count bytes/bases; params_offset counts seven-double rows.
// `initial` is 2^1020 / hap_len, computed on the CPU.
typedef struct {
    uint64_t read_offset;
    uint64_t hap_offset;
    uint64_t params_offset;
    uint32_t read_len;
    uint32_t hap_len;
    double initial;
} bmb_pairhmm_pair;

// One warp computes each pair. Row parameters are seven doubles per read row:
// m2m, m2i, m2d, i2m, i2i (= d2d), p_match, p_mismatch. `out_sum` receives
// the ordered sum of M+I on the final row; log10 remains a CPU operation.
int bmb_pairhmm(const uint8_t* read_bases, const uint8_t* hap_bases, const double* row_params,
                   const bmb_pairhmm_pair* pairs, uint32_t n, double* out_sum, float* out_ms);

// ---- BWA ksw_align2 experiment (shim/ksw.cu) ----

// Offsets into the packed host buffers. `scratch_offset` counts uint16_t
// elements and reserves four striped-query arrays; `row_offset` counts
// uint16_t target-row maxima. Both are assigned by the Rust wrapper.
typedef struct {
    uint64_t query_offset;
    uint64_t target_offset;
    uint64_t mat_offset;
    uint64_t scratch_offset;
    uint64_t row_offset;
    uint32_t query_len;
    uint32_t target_len;
    int32_t m;
    int32_t o_del;
    int32_t e_del;
    int32_t o_ins;
    int32_t e_ins;
    int32_t xtra;
    int32_t size;
} bmb_ksw_job;

typedef struct {
    int32_t score;
    int32_t te;
    int32_t qe;
    int32_t score2;
    int32_t te2;
    int32_t tb;
    int32_t qb;
} bmb_ksw_result;

// One CUDA thread evaluates one alignment in the same striped order as
// BWA 0.7.19. All pointers refer to huge-page-backed host memory. `scratch`
// and `row_maxima` are workspace owned by the caller; there is no device-side
// allocation or registration.
int bmb_ksw_align2_launch(bmb_stream stream, const uint8_t* queries, const uint8_t* targets,
                             const int8_t* matrices, const bmb_ksw_job* jobs, uint32_t n,
                             uint16_t* scratch, uint16_t* row_maxima, bmb_ksw_result* out,
                             bmb_ticket* ticket);

// The same results from a wavefront over the padded query (see ksw.cu): one
// warp per alignment, or (CUDA) two byte-sized alignments per warp in 16-bit
// halves (BMB_KSW_PAIR=0 turns that off); ~10x the striped kernel above on
// the GB10 before pairing. Targets and row maxima are staged in shared memory
// (targets up to ~4 kb); `row_maxima` is unused and kept for the ABI (callers
// pass NULL; implementations must not read or write it). Negative gap
// penalties are refused (cudaErrorInvalidValue), as are m > 8.
int bmb_ksw_align2_wave_launch(bmb_stream stream, const uint8_t* queries,
                                  const uint8_t* targets, const int8_t* matrices,
                                  const bmb_ksw_job* jobs, uint32_t n, uint16_t* row_maxima,
                                  bmb_ksw_result* out, bmb_ticket* ticket);

// One BWA ksw_extend2 call (see extend.cu). Offsets index the packed host
// buffers; all pointers refer to huge-page-backed host memory.
typedef struct {
    uint64_t query_offset;
    uint64_t target_offset;
    uint64_t mat_offset;
    uint32_t query_len;
    uint32_t target_len;
    int32_t m;
    int32_t o_del;
    int32_t e_del;
    int32_t o_ins;
    int32_t e_ins;
    int32_t w;
    int32_t end_bonus;
    int32_t zdrop;
    int32_t h0;
} bmb_extend_job;

typedef struct {
    int32_t score;
    int32_t qle;
    int32_t tle;
    int32_t gtle;
    int32_t gscore;
    int32_t max_off;
} bmb_extend_result;

// Queries up to 256 bases; every job needs query_len > 0 and m*m <= 64.
// Callers may launch concurrently with disjoint buffers and streams.
int bmb_ksw_extend2_launch(bmb_stream stream, const uint8_t* queries, const uint8_t* targets,
                              const int8_t* matrices, const bmb_extend_job* jobs, uint32_t n,
                              bmb_extend_result* out, bmb_ticket* ticket);

// ---- Fused left+right seed extension with band retries (shim/fused.cu) ----
// Design: docs/strategy/gpu-extend-fused-design.md.

// Scoring shared by every job of a launch (BWA mem defaults today).
typedef struct {
    int32_t m;                 // alphabet size, m*m <= 64
    int32_t o_del, e_del, o_ins, e_ins;
    int32_t w;                 // first band, 100; band i is w << i
    int32_t max_band_try;      // 2
    int32_t end_bonus_left;    // PEN_CLIP5
    int32_t end_bonus_right;   // PEN_CLIP3
    int32_t zdrop;
    int8_t  mat[64];           // m*m used
} bmb_fused_params;         // 104 bytes

typedef struct {
    uint64_t lq_off, lt_off;   // left query (reversed prefix) and target (reversed window)
    uint64_t rq_off, rt_off;   // right query (suffix) and target
    uint32_t lq_len, lt_len;   // lq_len == 0: no left (qbeg == 0)
    uint32_t rq_len, rt_len;   // rq_len == 0: no right on the GPU
    int32_t  h0;               // seed len * A
    int32_t  pad;
} bmb_fused_job;            // 56 bytes

typedef struct {
    bmb_extend_result left[2], right[2];
    int32_t n_left, n_right;   // calls made per side, 0..2
    int32_t right_h0;          // sc0
    int32_t pad;
} bmb_fused_result;         // 112 bytes

// Queries up to 256 bases per side; lq_len + rq_len > 0. Same contract as
// bmb_ksw_extend2_launch; `params` is copied at launch. Offsets index `queries`
// (lq, rq) and `targets` (lt, rt). Call i on a side used band w << i; left
// calls used h0 = job.h0, right calls right_h0. `order` is caller-owned
// workspace of n entries (huge-page host memory, read by the GPU in place):
// the launcher writes the jobs' length-binned order there. Results are in
// input order. The stream's priority is the caller's choice (bmb-gpu
// gives fused engines the greatest unless BMB_FUSED_PRIORITY=0).
int bmb_fused_extend_launch(bmb_stream stream, const uint8_t* queries, const uint8_t* targets,
                               const bmb_fused_params* params, const bmb_fused_job* jobs,
                               uint32_t n, uint32_t* order, bmb_fused_result* out,
                               bmb_ticket* ticket);

// ---- DeepVariant fast germline mode: minimizer aligner + FP8 Inception-v3 ----

// Open-addressed minimizer hash table slot (16 bytes, matches bmb-dv index binary).
typedef struct {
    uint64_t key_occ;  // ((kmer + 1) << 22) | min(occ, 0x3FFFFF)
    uint64_t val;      // single-hit packed locus if occ==1, else postings offset
} bmb_dv_slot;

// Seeded candidate locus (16 bytes).
typedef struct {
    uint32_t tid;
    int32_t  pos;
    uint16_t score;
    uint16_t strand;
    uint32_t pad;
} bmb_dv_locus;

// Paired-end alignment output from GPU (32 bytes).
typedef struct {
    uint32_t tid1, tid2;
    int32_t  pos1, pos2;
    int16_t  sc1, sc2;
    int32_t  tlen;
    uint8_t  mq1, mq2;
    uint8_t  strand1, strand2;
    uint8_t  ungapped1, ungapped2;
    uint8_t  proper, pad;
} bmb_dv_pair_out;

// Borrowed index view in huge-page host memory (read in place by the GPU).
typedef struct {
    const uint8_t*  ref_flat;
    const uint64_t* contig_offs;
    const uint32_t* contig_lens;
    const bmb_dv_slot* ht2;
    const uint64_t* postings2;
    size_t postings2_len;
    uint64_t ht2_mask;
    uint32_t max_occ2;
    const bmb_dv_slot* ht;
    const uint64_t* postings;
    size_t   ref_len;
    size_t   postings_len;
    uint32_t n_contigs;
    uint32_t ht_bits;
    uint32_t max_occ;
    uint32_t read_len;
} bmb_dv_index;

// Caller-owned HostBuf scratch for one minalign chunk of up to `cap_pairs` pairs.
typedef struct {
    bmb_dv_locus* top1;      // cap_pairs * 16
    bmb_dv_locus* top2;      // cap_pairs * 16
    uint8_t*      rep1;      // cap_pairs
    uint8_t*      rep2;      // cap_pairs
    uint8_t*      mocc1;     // cap_pairs
    uint8_t*      mocc2;     // cap_pairs
    uint32_t*     slow_idx;  // cap_pairs (reused for R1 then R2)
    uint32_t*     slow_cnt;  // 1 u32 counter in host memory
    uint32_t*     k51_idx;
    uint32_t*     k51_cnt;
    uint16_t*     rescue_scores; // [mid queue slot][mate][candidate], score * 2 + ungapped
    uint32_t      cap_pairs;
} bmb_dv_align_scratch;

// Opaque Pass-1 minimizer alignment session bound to a caller-owned `bmb_dv_index`,
// the active CUDA device, and a dedicated per-session non-blocking CUDA stream.
// On hardware-unified GPUs (`integrated == 1 || pageableMemoryAccessUsesHostPageTables == 1`),
// holds zero-copy host pointers (zero VRAM allocation). On discrete PCIe GPUs (including
// open-module HMM hosts) or when `BMB_DV_DISCRETE_VRAM=1`, uploads the index once, verifies
// free VRAM via `cudaMemGetInfo`, pre-allocates bounded per-chunk VRAM staging/scratch for
// up to `cap_pairs` pairs, and synchronizes all index H2D copies before returning.
typedef struct bmb_dv_align_session_s* bmb_dv_align_session;

int bmb_dv_align_session_create(const bmb_dv_index* idx,
                                uint32_t cap_pairs, bmb_dv_align_session* out);
// Same as `bmb_dv_align_session_create` with explicit mode override (`mode_override < 0`:
// auto/env; `0`: force zero-copy; `1`: force discrete VRAM). Primarily for deterministic testing
// without mutating process-wide environment variables.
int bmb_dv_align_session_create_with_mode(const bmb_dv_index* idx,
                                          uint32_t cap_pairs, int mode_override,
                                          bmb_dv_align_session* out);
// Set `seed_reads` to zero only when replaying the same batch on its exclusive scratch/session
// (e.g. after learning chunk-0 insert-size penalties).
int bmb_dv_align_session_batch(bmb_dv_align_session session,
                               const uint8_t* r1_2b, const uint8_t* r2_2b, uint32_t n_pairs,
                               const bmb_dv_align_scratch* scratch, bmb_dv_pair_out* out,
                               int pestat_low, int pestat_high, const int16_t* isz_pen,
                               int seed_reads, float* out_ms);
void bmb_dv_align_session_destroy(bmb_dv_align_session session);

// Run one standalone split two-stage minimizer alignment batch (zero-copy on unified
// memory / Metal). On discrete CUDA this one-shot helper creates and destroys a scoped
// session per call (re-uploading the index each call); prefer `bmb_dv_align_session` for
// multi-batch loops. Writes GPU elapsed milliseconds to `*out_ms` (if non-null).
// Set `seed_reads` to zero only when replaying the same batch on its exclusive scratch.
int bmb_dv_minalign_batch(bmb_stream stream, const bmb_dv_index* idx,
                          const uint8_t* r1_2b, const uint8_t* r2_2b, uint32_t n_pairs,
                          const bmb_dv_align_scratch* scratch, bmb_dv_pair_out* out,
                          int pestat_low, int pestat_high, const int16_t* isz_pen,
                          int seed_reads, float* out_ms);

// Opaque handle for DeepVariant / DeepSomatic GPU inference (optional Small Model MLP +
// FP8/FP16 Inception-v3).
typedef struct bmb_dv_engine_s* bmb_dv_engine;

// Maximum supported output class count for DeepVariant / DeepSomatic models.
#define BMB_DV_MAX_CLASSES 16

// Model tensor geometry for `bmb_dv_engine_create_ex`.
// Set `sm_in_feats = 0` (with `sm_weights_path = NULL`) when the model has no Small Model.
typedef struct {
    int32_t img_h;       // Pileup height (e.g. 100 WGS/WES, 200 DeepSomatic, 100 long-read)
    int32_t img_w;       // Pileup width (e.g. 221, 199, or 147)
    int32_t img_c;       // Pileup channels (e.g. 7 WGS/WES/DeepSomatic, 8..16 long-read)
    int32_t n_classes;   // Output classes (e.g. 3 for DeepVariant / DeepSomatic)
    int32_t sm_in_feats; // Small Model input features (0 = no Small Model; 70 for DV 1.10 WGS)
    int32_t sm_hidden1;  // Small Model hidden layer 1 width (0 if no Small Model; 750 for DV 1.10)
    int32_t sm_hidden2;  // Small Model hidden layer 2 width (0 if no Small Model; 750 for DV 1.10)
} bmb_dv_model_spec;

// Shared spec validator used by both CUDA and Metal shims (mirrors Rust `DvModelSpec::validate`).
static inline int bmb_dv_validate_model_spec(const bmb_dv_model_spec* spec,
                                             const char* sm_weights_path) {
    if (!spec) return 0;
    if (spec->img_h < 16 || spec->img_h > 1024
        || spec->img_w < 16 || spec->img_w > 1024
        || spec->img_c < 1 || spec->img_c > 64
        || spec->n_classes < 2 || spec->n_classes > BMB_DV_MAX_CLASSES) {
        return 0;
    }
    if (spec->sm_in_feats == 0) {
        return sm_weights_path == NULL && spec->sm_hidden1 == 0 && spec->sm_hidden2 == 0;
    }
    return sm_weights_path != NULL
        && spec->sm_in_feats >= 1 && spec->sm_in_feats <= 4096
        && spec->sm_hidden1 >= 1 && spec->sm_hidden1 <= 4096
        && spec->sm_hidden2 >= 1 && spec->sm_hidden2 <= 4096;
}

// Create a DeepVariant / DeepSomatic inference engine for `spec` and requested `batch_size`
// (must be a positive multiple of 8, <= 256). The backend may lower the active batch size
// (preserving a positive multiple of 8) to stay within the 512 MiB ADR-0001 memory budget;
// callers MUST query `bmb_dv_engine_batch_size(*out)` and pass batches of that size.
int bmb_dv_engine_create_ex(const char* sm_weights_path, const char* inc_weights_path,
                            const char* schedule_path, const bmb_dv_model_spec* spec,
                            int batch_size, bmb_dv_engine* out);
int bmb_dv_engine_create(const char* sm_weights_path, const char* inc_weights_path,
                         const char* schedule_path, int batch_size, bmb_dv_engine* out);
void bmb_dv_engine_destroy(bmb_dv_engine engine);
int bmb_dv_engine_batch_size(bmb_dv_engine engine);
// Returns 1 if the engine runs FP8-E4M3 Inception-v3, 0 for FP16.
int bmb_dv_engine_is_fp8(bmb_dv_engine engine);

// Evaluate Small Model MLP on `n` examples (`feats`: n * sm_in_feats f32s) ->
// `out_probs` (n * n_classes f32 softmax probs). Fails if the engine has no Small Model.
int bmb_dv_small_model_batch(bmb_dv_engine engine, const float* feats, uint32_t n, float* out_probs);

// Async double-buffered Inception-v3 submission on one of two internal ping-pong slots (`slot` in {0, 1}).
// `u8_imgs`: `batch_size * img_h * img_w * img_c` uint8 pileup tensor in host memory.
// Call `bmb_dv_inception_submit(engine, slot, u8_imgs)`, render the next batch on CPU,
// then call `bmb_dv_inception_sync(engine, slot, out_probs)` to retrieve `batch_size * n_classes` softmax f32s.
int bmb_dv_inception_submit(bmb_dv_engine engine, int slot, const uint8_t* u8_imgs);
int bmb_dv_inception_sync(bmb_dv_engine engine, int slot, float* out_probs);

#ifdef __cplusplus
}
#endif
