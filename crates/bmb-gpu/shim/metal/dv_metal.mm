// Metal + MPSGraph backend for `bmb run --caller deepvariant` (`--features metal`).
//
// - Minimizer aligner (`bmb_dv_minalign_batch`): dispatches `dv_minalign.metal`
//   directly over zero-copy `HostBuf` wrappers (`nm_bind` / `bmb_host_register`)
//   in one single `MTLCommandBuffer` (zero mid-batch CPU roundtrips).
// - DeepVariant 1.10.0 inference (`bmb_dv_engine_*`): compiles the Small Model
//   MLP (FP32) and 95-layer Inception-v3 schedule (FP16 NHWC) into native
//   `MPSGraphExecutable`s targeting Apple Silicon GPU / Neural Accelerators,
//   with double-buffered async `MPSCommandBuffer` ping-pong submission.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <MetalPerformanceShaders/MetalPerformanceShaders.h>
#import <MetalPerformanceShadersGraph/MetalPerformanceShadersGraph.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "../bmb_gpu.h"
#include "bmb_metal_internal.h"

namespace {

constexpr int DV_K = 21;
constexpr int DV_MAX_RLEN = 160;
constexpr int DV_TOPK = 16;
constexpr int SM_CAP = 8192;

struct DvSeedParams {
    uint64_t ht_mask;
    uint32_t n_reads;
    int32_t  rlen;
    uint32_t max_occ;
    uint32_t pad;
};

struct DvPairParams {
    uint32_t n_pairs;
    int32_t  rlen;
    int32_t pestat_low, pestat_high, mate_ceiling;
};

struct DvPipelines {
    id<MTLComputePipelineState> zero_u32;
    id<MTLComputePipelineState> seed_unique;
    id<MTLComputePipelineState> seed_repeat;
    id<MTLComputePipelineState> seed_k51;
    id<MTLComputePipelineState> score_mid;
    id<MTLComputePipelineState> pair_unique;
    id<MTLComputePipelineState> pair_fast;
    id<MTLComputePipelineState> pair_rescue;
    int status;
};

static DvPipelines* dv_pipelines(nm_context* ctx) {
    static DvPipelines p;
    static dispatch_once_t once;
    dispatch_once(&once, ^{
        int st = NM_OK;
        p.zero_u32    = nm_pipeline(ctx, @"dv_zero_u32_kernel", &st);
        if (!st) p.seed_unique = nm_pipeline(ctx, @"dv_seed_unique_kernel", &st);
        if (!st) p.seed_repeat = nm_pipeline(ctx, @"dv_seed_repeat_kernel", &st);
        if (!st) p.seed_k51 = nm_pipeline(ctx, @"dv_seed_k51_kernel", &st);
        if (!st) p.score_mid = nm_pipeline(ctx, @"dv_score_mid_kernel", &st);
        if (!st) p.pair_unique = nm_pipeline(ctx, @"dv_pair_unique_kernel", &st);
        if (!st) p.pair_fast   = nm_pipeline(ctx, @"dv_score_and_pair_fast_kernel", &st);
        if (!st) p.pair_rescue = nm_pipeline(ctx, @"dv_score_and_pair_rescue_kernel", &st);
        if (!st && (p.seed_repeat.threadExecutionWidth != 32 || p.seed_k51.threadExecutionWidth != 32
                    || p.pair_rescue.threadExecutionWidth != 32)) {
            st = NM_PIPELINE;
        }
        p.status = st;
    });
    return &p;
}

static inline uint16_t f32_to_f16_bits(float f) {
    __fp16 h = (__fp16)f;
    uint16_t u = 0;
    memcpy(&u, &h, 2);
    return u;
}

struct DvOp {
    std::string kind;
    int out_id = 0, widx = -1, kh = 0, kw = 0, sh = 1, sw = 1, same = 0;
    std::vector<int> in_ids;
};

struct DvShape {
    int H = 0, W = 0, C = 0;
};

static inline bool out_hw_pad(int Hi, int Wi, int kH, int kW, int sh, int sw, int same, int& Ho, int& Wo) {
    if (Hi <= 0 || Wi <= 0 || kH <= 0 || kW <= 0 || sh <= 0 || sw <= 0) return false;
    int64_t ho = 0, wo = 0;
    if (same) {
        ho = ((int64_t)Hi + (int64_t)sh - 1) / (int64_t)sh;
        wo = ((int64_t)Wi + (int64_t)sw - 1) / (int64_t)sw;
    } else {
        if (Hi < kH || Wi < kW) return false;
        ho = ((int64_t)Hi - (int64_t)kH) / (int64_t)sh + 1;
        wo = ((int64_t)Wi - (int64_t)kW) / (int64_t)sw + 1;
    }
    if (ho <= 0 || wo <= 0 || ho > 65535 || wo > 65535) return false;
    Ho = (int)ho;
    Wo = (int)wo;
    return true;
}

struct DvConvW {
    int co = 0, kh = 0, kw = 0, ci = 0;
    std::vector<uint16_t> w_hwio_f16;
    std::vector<uint16_t> b_f16;
};

} // namespace

struct bmb_dv_engine_s {
    int batch_size = 64;
    int img_h = 100;
    int img_w = 221;
    int img_c = 7;
    int n_classes = 3;
    int sm_in = 0;
    int sm_h1 = 0;
    int sm_h2 = 0;
    size_t img_bytes = 0;
    bool has_small_model = false;
    id<MTLDevice> device = nil;
    id<MTLCommandQueue> queue = nil;
    // Small Model MLP (FP32 MPSGraphExecutable, fixed SM_CAP rows; optional)
    MPSGraphExecutable* sm_exe = nil;
    id<MTLBuffer> sm_in_buf = nil;
    id<MTLBuffer> sm_out_buf = nil;
    MPSGraphTensorData* sm_in_td = nil;
    MPSGraphTensorData* sm_out_td = nil;
    // Inception-v3 (FP16 NHWC MPSGraphExecutable, double-buffered async slots)
    MPSGraphExecutable* inc_exe = nil;
    id<MTLBuffer> inc_in_buf[2] = {nil, nil};
    id<MTLBuffer> inc_out_buf[2] = {nil, nil};
    MPSGraphTensorData* inc_in_td[2] = {nil, nil};
    MPSGraphTensorData* inc_out_td[2] = {nil, nil};
    MPSCommandBuffer* inflight[2] = {nil, nil};
};

extern "C" int bmb_dv_minalign_batch(
    bmb_stream stream, const bmb_dv_index* idx,
    const uint8_t* r1_2b, const uint8_t* r2_2b, uint32_t n_pairs,
    const bmb_dv_align_scratch* scratch, bmb_dv_pair_out* out,
    int pestat_low, int pestat_high, const int16_t* isz_pen, int seed_reads,
    float* out_ms
) {
    if (n_pairs == 0) {
        if (out_ms) *out_ms = 0.0f;
        return NM_OK;
    }
    if (!idx || !r1_2b || !r2_2b || !scratch || !out || !isz_pen || pestat_low < 0 || pestat_high < pestat_low) return NM_INVALID;
    if (!idx->ref_flat || !idx->contig_offs || !idx->contig_lens || !idx->ht || (idx->ht2_mask && !idx->ht2)
        || (idx->postings2_len > 0 && !idx->postings2)
        || (idx->postings_len > 0 && !idx->postings)) {
        return NM_INVALID;
    }
    if (!scratch->top1 || !scratch->top2 || !scratch->rep1 || !scratch->rep2
        || !scratch->mocc1 || !scratch->mocc2 || !scratch->slow_idx || !scratch->slow_cnt
        || !scratch->rescue_scores || !scratch->k51_idx || !scratch->k51_cnt) {
        return NM_INVALID;
    }
    if (n_pairs > scratch->cap_pairs) return NM_INVALID;
    if (idx->read_len < (uint32_t)DV_K || idx->read_len > (uint32_t)DV_MAX_RLEN) return NM_INVALID;
    if (idx->ht_bits == 0 || idx->ht_bits > 30 || idx->ht2_mask >= (1ULL << 28)) return NM_INVALID;
    if (idx->n_contigs == 0 || idx->ref_len == 0) return NM_INVALID;

    @autoreleasepool {
        nm_context* ctx = nm_get();
        if (ctx->status) return ctx->status;
        DvPipelines* p = dv_pipelines(ctx);
        if (p->status) return p->status;

        id<MTLCommandQueue> queue = stream ? (__bridge id<MTLCommandQueue>)stream : ctx->queue;
        if (!queue) return NM_INVALID;

        const size_t ht2_bytes = (idx->ht2_mask + 1) * sizeof(bmb_dv_slot);
        const size_t ht_bytes = ((size_t)1 << idx->ht_bits) * sizeof(bmb_dv_slot);
        const size_t post_bytes = idx->postings_len ? (idx->postings_len * sizeof(uint64_t)) : sizeof(uint64_t);
        const size_t reads_bytes = (size_t)n_pairs * (size_t)idx->read_len;
        const size_t top_bytes = (size_t)scratch->cap_pairs * DV_TOPK * sizeof(bmb_dv_locus);
        const size_t u8_bytes = (size_t)scratch->cap_pairs;
        const size_t slow_idx_bytes = (size_t)scratch->cap_pairs * sizeof(uint32_t);
        const size_t out_bytes = (size_t)n_pairs * sizeof(bmb_dv_pair_out);

        NSUInteger off_ref = 0, off_coffs = 0, off_clens = 0, off_ht = 0, off_post = 0;
        NSUInteger off_r1 = 0, off_r2 = 0, off_top1 = 0, off_top2 = 0;
        NSUInteger off_rep1 = 0, off_rep2 = 0, off_mocc1 = 0, off_mocc2 = 0;
        NSUInteger off_pen = 0, off_ht2 = 0, off_post2 = 0, off_kidx = 0, off_kcnt = 0;
        NSUInteger off_scores = 0, off_sidx = 0, off_scnt = 0, off_out = 0;

        id<MTLBuffer> b_ref   = nm_bind(ctx, idx->ref_flat, idx->ref_len, &off_ref);
        id<MTLBuffer> b_coffs = nm_bind(ctx, idx->contig_offs, (size_t)idx->n_contigs * sizeof(uint64_t), &off_coffs);
        id<MTLBuffer> b_clens = nm_bind(ctx, idx->contig_lens, (size_t)idx->n_contigs * sizeof(uint32_t), &off_clens);
        id<MTLBuffer> b_ht    = nm_bind(ctx, idx->ht, ht_bytes, &off_ht);
        id<MTLBuffer> b_scnt  = nm_bind(ctx, scratch->slow_cnt, sizeof(uint32_t), &off_scnt);
        id<MTLBuffer> b_post  = idx->postings_len > 0
            ? nm_bind(ctx, idx->postings, post_bytes, &off_post)
            : b_scnt;
        if (idx->postings_len == 0) off_post = off_scnt;
        id<MTLBuffer> b_r1    = nm_bind(ctx, r1_2b, reads_bytes, &off_r1);
        id<MTLBuffer> b_r2    = nm_bind(ctx, r2_2b, reads_bytes, &off_r2);
        id<MTLBuffer> b_top1  = nm_bind(ctx, scratch->top1, top_bytes, &off_top1);
        id<MTLBuffer> b_top2  = nm_bind(ctx, scratch->top2, top_bytes, &off_top2);
        id<MTLBuffer> b_rep1  = nm_bind(ctx, scratch->rep1, u8_bytes, &off_rep1);
        id<MTLBuffer> b_rep2  = nm_bind(ctx, scratch->rep2, u8_bytes, &off_rep2);
        id<MTLBuffer> b_mocc1 = nm_bind(ctx, scratch->mocc1, u8_bytes, &off_mocc1);
        id<MTLBuffer> b_mocc2 = nm_bind(ctx, scratch->mocc2, u8_bytes, &off_mocc2);
        id<MTLBuffer> b_sidx  = nm_bind(ctx, scratch->slow_idx, slow_idx_bytes, &off_sidx);
        id<MTLBuffer> b_kidx = nm_bind(ctx, scratch->k51_idx, slow_idx_bytes, &off_kidx);
        id<MTLBuffer> b_kcnt = nm_bind(ctx, scratch->k51_cnt, sizeof(uint32_t), &off_kcnt);
        id<MTLBuffer> b_ht2 = idx->ht2_mask ? nm_bind(ctx, idx->ht2, ht2_bytes, &off_ht2) : nil;
        id<MTLBuffer> b_post2 = idx->postings2_len
            ? nm_bind(ctx, idx->postings2, idx->postings2_len * sizeof(uint64_t), &off_post2) : b_scnt;
        if (!idx->postings2_len) off_post2 = off_scnt;
        id<MTLBuffer> b_pen   = nm_bind(ctx, isz_pen, 4096 * sizeof(int16_t), &off_pen);
        id<MTLBuffer> b_out   = nm_bind(ctx, out, out_bytes, &off_out);

        id<MTLBuffer> b_scores = nm_bind(ctx, scratch->rescue_scores,
            u8_bytes * 2 * DV_TOPK * sizeof(uint16_t), &off_scores);
        if (!b_scores || !b_ref || !b_coffs || !b_clens || !b_ht || !b_post || !b_r1 || !b_r2
            || !b_top1 || !b_top2 || !b_rep1 || !b_rep2 || !b_mocc1 || !b_mocc2
            || !b_sidx || !b_scnt || !b_out || !b_pen || !b_kidx || !b_kcnt || (idx->ht2_mask && !b_ht2) || !b_post2) {
            return NM_WRAP;
        }

        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        if (!cmd) return NM_COMMAND;
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        if (!enc) return NM_COMMAND;

        DvSeedParams sp = {};
        sp.ht_mask = ((uint64_t)1 << idx->ht_bits) - 1ULL;
        sp.n_reads = n_pairs;
        sp.rlen = (int32_t)idx->read_len;
        sp.max_occ = idx->max_occ;

        DvPairParams pp = {};
        pp.n_pairs = n_pairs;
        pp.rlen = (int32_t)idx->read_len;
        pp.pestat_low = pestat_low;
        pp.pestat_high = pestat_high;
        pp.mate_ceiling = pp.rlen;
        for (int j = 0; j < 4096; ++j) pp.mate_ceiling = std::max(pp.mate_ceiling, pp.rlen - int(isz_pen[j]));

        const NSUInteger blocks = (NSUInteger(n_pairs) + 255) / 256;
        const NSUInteger repeat_tgs = std::min<NSUInteger>(std::max<NSUInteger>(256, blocks * 2), 8192);
        const NSUInteger rescue_tgs = std::min<NSUInteger>(std::max<NSUInteger>(64, blocks * 4), 16384);

        DvSeedParams sp2 = sp;
        sp2.ht_mask = idx->ht2_mask;
        sp2.max_occ = idx->max_occ2;

        static const bool profile = getenv("BMB_DV_PROFILE") != nullptr;
        double elapsed_ms = 0, t[8] = {};
        uint32_t slow_count[2] = {}, k51_count[2] = {};
        auto finish_profile_segment = [&](double& ms) -> bool {
            [enc endEncoding];
            [cmd commit];
            [cmd waitUntilCompleted];
            if (cmd.status != MTLCommandBufferStatusCompleted) return false;
            ms = (cmd.GPUEndTime - cmd.GPUStartTime) * 1e3;
            elapsed_ms += ms;
            cmd = [queue commandBuffer];
            enc = [cmd computeCommandEncoder];
            return enc != nil;
        };
        auto encode_seed = [&](id<MTLBuffer> b_reads, NSUInteger off_reads,
                               id<MTLBuffer> b_top, NSUInteger off_top,
                               id<MTLBuffer> b_rep, NSUInteger off_rep,
                               id<MTLBuffer> b_mocc, NSUInteger off_mocc, int mate) -> bool {
            // 1. Zero slow_cnt
            [enc setComputePipelineState:p->zero_u32];
            [enc setBuffer:b_scnt offset:off_scnt atIndex:0];
            [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1) threadsPerThreadgroup:MTLSizeMake(1, 1, 1)];

            [enc setBuffer:b_kcnt offset:off_kcnt atIndex:0];
            [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1) threadsPerThreadgroup:MTLSizeMake(1, 1, 1)];

            // 2. Stage 1a: unique fast path
            [enc setComputePipelineState:p->seed_unique];
            [enc setBuffer:b_reads offset:off_reads atIndex:0];
            [enc setBuffer:b_ht    offset:off_ht    atIndex:1];
            [enc setBuffer:b_top   offset:off_top   atIndex:2];
            [enc setBuffer:b_rep   offset:off_rep   atIndex:3];
            [enc setBuffer:b_mocc  offset:off_mocc  atIndex:4];
            [enc setBuffer:b_sidx  offset:off_sidx  atIndex:5];
            [enc setBuffer:b_scnt  offset:off_scnt  atIndex:6];
            [enc setBytes:&sp length:sizeof(sp) atIndex:7];
            [enc dispatchThreadgroups:MTLSizeMake(blocks, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

            const int seg = (mate - 1) * 3;
            if (profile && !finish_profile_segment(t[seg])) return false;
            // 3. Stage 1b: simdgroup-cooperative repeat seeder (2 warps = 64 threads/tg, LTAB=256)
            for (int tier = 1; tier <= (idx->ht2_mask ? 2 : 1); ++tier) {
                bool long_seed = tier == 2;
                [enc setComputePipelineState:(long_seed ? p->seed_k51 : p->seed_repeat)];
                [enc setBuffer:b_reads offset:off_reads atIndex:0];
                [enc setBuffer:(long_seed ? b_ht2 : b_ht) offset:(long_seed ? off_ht2 : off_ht) atIndex:1];
                [enc setBuffer:(long_seed ? b_post2 : b_post) offset:(long_seed ? off_post2 : off_post) atIndex:2];
                [enc setBuffer:(long_seed ? b_kidx : b_sidx) offset:(long_seed ? off_kidx : off_sidx) atIndex:3];
                [enc setBuffer:(long_seed ? b_kcnt : b_scnt) offset:(long_seed ? off_kcnt : off_scnt) atIndex:4];
                [enc setBuffer:b_top   offset:off_top   atIndex:5];
                [enc setBuffer:b_rep   offset:off_rep   atIndex:6];
                [enc setBuffer:b_mocc  offset:off_mocc  atIndex:7];
                [enc setBytes:(long_seed ? &sp2 : &sp) length:sizeof(sp) atIndex:8];
                [enc setBuffer:b_kidx offset:off_kidx atIndex:9];
                [enc setBuffer:b_kcnt offset:off_kcnt atIndex:10];
                [enc dispatchThreadgroups:MTLSizeMake(repeat_tgs, 1, 1) threadsPerThreadgroup:MTLSizeMake(64, 1, 1)];
                if (profile) {
                    if (!finish_profile_segment(t[seg + tier])) return false;
                    slow_count[mate - 1] = *scratch->slow_cnt;
                    k51_count[mate - 1] = *scratch->k51_cnt;
                }
            }
            return true;
        };

        if (seed_reads) {
            if (!encode_seed(b_r1, off_r1, b_top1, off_top1, b_rep1, off_rep1, b_mocc1, off_mocc1, 1)) return NM_COMMAND;
            if (!encode_seed(b_r2, off_r2, b_top2, off_top2, b_rep2, off_rep2, b_mocc2, off_mocc2, 2)) return NM_COMMAND;
        }

        // Stage 2: zero slow_cnt -> pair fast -> pair rescue
        [enc setComputePipelineState:p->zero_u32];
        [enc setBuffer:b_scnt offset:off_scnt atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1) threadsPerThreadgroup:MTLSizeMake(1, 1, 1)];

        // Reuse the completed k51 queue for pairs needing multi-candidate scoring.
        [enc setBuffer:b_kcnt offset:off_kcnt atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1) threadsPerThreadgroup:MTLSizeMake(1, 1, 1)];

        [enc setComputePipelineState:p->pair_unique];
        [enc setBuffer:b_r1    offset:off_r1    atIndex:0];
        [enc setBuffer:b_r2    offset:off_r2    atIndex:1];
        [enc setBuffer:b_top1  offset:off_top1  atIndex:2];
        [enc setBuffer:b_top2  offset:off_top2  atIndex:3];
        [enc setBuffer:b_rep1  offset:off_rep1  atIndex:4];
        [enc setBuffer:b_rep2  offset:off_rep2  atIndex:5];
        [enc setBuffer:b_mocc1 offset:off_mocc1 atIndex:6];
        [enc setBuffer:b_mocc2 offset:off_mocc2 atIndex:7];
        [enc setBuffer:b_ref   offset:off_ref   atIndex:8];
        [enc setBuffer:b_coffs offset:off_coffs atIndex:9];
        [enc setBuffer:b_clens offset:off_clens atIndex:10];
        [enc setBuffer:b_kidx  offset:off_kidx  atIndex:11];
        [enc setBuffer:b_kcnt  offset:off_kcnt  atIndex:12];
        [enc setBuffer:b_out   offset:off_out   atIndex:13];
        [enc setBytes:&pp length:sizeof(pp) atIndex:14];
        [enc setBuffer:b_pen offset:off_pen atIndex:15];
        [enc dispatchThreadgroups:MTLSizeMake(blocks, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

        [enc setComputePipelineState:p->score_mid];
        [enc setBuffer:b_sidx offset:off_sidx atIndex:11];
        [enc setBuffer:b_scnt offset:off_scnt atIndex:12];
        [enc setBuffer:b_scores offset:off_scores atIndex:16];
        [enc setBuffer:b_kidx offset:off_kidx atIndex:17];
        [enc setBuffer:b_kcnt offset:off_kcnt atIndex:18];
        [enc dispatchThreadgroups:MTLSizeMake((NSUInteger(n_pairs) + 31) / 32, 1, 1) threadsPerThreadgroup:MTLSizeMake(128, 1, 1)];

        [enc setComputePipelineState:p->pair_fast];
        [enc dispatchThreadgroups:MTLSizeMake(blocks, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];

        if (profile && !finish_profile_segment(t[6])) return NM_COMMAND;
        [enc setComputePipelineState:p->pair_rescue];
        [enc setBuffer:b_r1    offset:off_r1    atIndex:0];
        [enc setBuffer:b_r2    offset:off_r2    atIndex:1];
        [enc setBuffer:b_top1  offset:off_top1  atIndex:2];
        [enc setBuffer:b_top2  offset:off_top2  atIndex:3];
        [enc setBuffer:b_rep1  offset:off_rep1  atIndex:4];
        [enc setBuffer:b_rep2  offset:off_rep2  atIndex:5];
        [enc setBuffer:b_mocc1 offset:off_mocc1 atIndex:6];
        [enc setBuffer:b_mocc2 offset:off_mocc2 atIndex:7];
        [enc setBuffer:b_sidx  offset:off_sidx  atIndex:8];
        [enc setBuffer:b_scnt  offset:off_scnt  atIndex:9];
        [enc setBuffer:b_ref   offset:off_ref   atIndex:10];
        [enc setBuffer:b_coffs offset:off_coffs atIndex:11];
        [enc setBuffer:b_clens offset:off_clens atIndex:12];
        [enc setBuffer:b_out   offset:off_out   atIndex:13];
        [enc setBytes:&pp length:sizeof(pp) atIndex:14];
        [enc setBuffer:b_pen offset:off_pen atIndex:15];
        [enc setBuffer:b_scores offset:off_scores atIndex:16];
        [enc setBuffer:b_kidx offset:off_kidx atIndex:17];
        [enc dispatchThreadgroups:MTLSizeMake(rescue_tgs, 1, 1) threadsPerThreadgroup:MTLSizeMake(128, 1, 1)];

        [enc endEncoding];
        [cmd commit];
        [cmd waitUntilCompleted];
        if (cmd.status != MTLCommandBufferStatusCompleted) {
            NSLog(@"bmb-gpu: dv_minalign failed: %@", cmd.error);
            return NM_COMMAND;
        }
        if (profile || out_ms) {
            t[7] = (cmd.GPUEndTime - cmd.GPUStartTime) * 1e3;
            elapsed_ms += t[7];
            if (out_ms) *out_ms = (float)elapsed_ms;
            if (profile) fprintf(stderr,
                "[dv-gpu-prof] n=%u | r1_u=%.1fms r1_rep=%.1fms(%u) r1_k51=%.1fms(%u) | r2_u=%.1fms r2_rep=%.1fms(%u) r2_k51=%.1fms(%u) | pair_fast=%.1fms pair_resc=%.1fms(%u) | sum=%.1fms\n",
                n_pairs, t[0], t[1], slow_count[0], t[2], k51_count[0], t[3], t[4],
                slow_count[1], t[5], k51_count[1], t[6], t[7], *scratch->slow_cnt, elapsed_ms);
        }
        return NM_OK;
    }
}

extern "C" void bmb_dv_engine_destroy(bmb_dv_engine eng) {
    if (!eng) return;
    @autoreleasepool {
        for (int s = 0; s < 2; ++s) {
            if (eng->inflight[s]) {
                [eng->inflight[s] waitUntilCompleted];
                eng->inflight[s] = nil;
            }
        }
        delete eng;
    }
}

extern "C" int bmb_dv_engine_create_ex(
    const char* sm_weights_path, const char* inc_weights_path,
    const char* schedule_path, const bmb_dv_model_spec* spec,
    int batch_size, bmb_dv_engine* out
) {
    if (!inc_weights_path || !schedule_path || !out) return NM_INVALID;
    if (!bmb_dv_validate_model_spec(spec, sm_weights_path)) return NM_INVALID;
    if (batch_size <= 0 || batch_size > 256 || (batch_size % 8) != 0) return NM_INVALID;
    *out = nullptr;

    @autoreleasepool {
        nm_context* ctx = nm_get();
        if (ctx->status) return ctx->status;

        auto* eng = new bmb_dv_engine_s();
        eng->batch_size = batch_size;
        eng->img_h = spec->img_h;
        eng->img_w = spec->img_w;
        eng->img_c = spec->img_c;
        eng->n_classes = spec->n_classes;
        eng->sm_in = spec->sm_in_feats;
        eng->sm_h1 = spec->sm_hidden1;
        eng->sm_h2 = spec->sm_hidden2;
        eng->img_bytes = (size_t)spec->img_h * (size_t)spec->img_w * (size_t)spec->img_c;
        eng->has_small_model = (spec->sm_in_feats > 0);
        eng->device = ctx->device;
        eng->queue = [ctx->device newCommandQueue];
        if (!eng->queue) {
            bmb_dv_engine_destroy(eng);
            return NM_NO_DEVICE;
        }

        MPSGraphDevice* gdev = [MPSGraphDevice deviceWithMTLDevice:eng->device];
        constexpr size_t MAX_ENGINE_BYTES = (size_t)512 * 1024 * 1024;
        size_t sm_budget_bytes = 0;

        // 1. Load, validate, and compile optional Small Model MLP (FP32)
        if (eng->has_small_model) {
            FILE* wf = fopen(sm_weights_path, "rb");
            if (!wf) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
            const size_t n_in = (size_t)eng->sm_in;
            const size_t n_h1 = (size_t)eng->sm_h1;
            const size_t n_h2 = (size_t)eng->sm_h2;
            const size_t n_cls = (size_t)eng->n_classes;
            // Account for Small Model weights, input/output buffers, and peak MPSGraph
            // FP32 hidden-layer + logit activations (`h0`, `h1`, `lg`) at `SM_CAP`,
            // matching CUDA's ADR-0001 512 MiB accounting.
            sm_budget_bytes =
                (n_in * n_h1 + n_h1 + n_h1 * n_h2 + n_h2 + n_h2 * n_cls + n_cls) * sizeof(float)
                + (size_t)SM_CAP * (n_in + n_h1 + n_h2 + 2u * n_cls) * sizeof(float);
            if (sm_budget_bytes >= MAX_ENGINE_BYTES) {
                fclose(wf); bmb_dv_engine_destroy(eng); return NM_INVALID;
            }
            std::vector<float> W0(n_in * n_h1), b0(n_h1), W1(n_h1 * n_h2), b1(n_h2), W2(n_h2 * n_cls), b2(n_cls);
            bool ok = fread(W0.data(), 4, W0.size(), wf) == W0.size()
                   && fread(b0.data(), 4, b0.size(), wf) == b0.size()
                   && fread(W1.data(), 4, W1.size(), wf) == W1.size()
                   && fread(b1.data(), 4, b1.size(), wf) == b1.size()
                   && fread(W2.data(), 4, W2.size(), wf) == W2.size()
                   && fread(b2.data(), 4, b2.size(), wf) == b2.size()
                   && fgetc(wf) == EOF;
            fclose(wf);
            if (!ok) { bmb_dv_engine_destroy(eng); return NM_INVALID; }

            MPSGraph* g = [MPSGraph new];
            MPSGraphTensor* x = [g placeholderWithShape:@[@(SM_CAP), @(eng->sm_in)] dataType:MPSDataTypeFloat32 name:@"sm_x"];
            MPSGraphTensor* tW0 = [g constantWithData:[NSData dataWithBytes:W0.data() length:W0.size() * 4] shape:@[@(eng->sm_in), @(eng->sm_h1)] dataType:MPSDataTypeFloat32];
            MPSGraphTensor* tb0 = [g constantWithData:[NSData dataWithBytes:b0.data() length:b0.size() * 4] shape:@[@1, @(eng->sm_h1)] dataType:MPSDataTypeFloat32];
            MPSGraphTensor* tW1 = [g constantWithData:[NSData dataWithBytes:W1.data() length:W1.size() * 4] shape:@[@(eng->sm_h1), @(eng->sm_h2)] dataType:MPSDataTypeFloat32];
            MPSGraphTensor* tb1 = [g constantWithData:[NSData dataWithBytes:b1.data() length:b1.size() * 4] shape:@[@1, @(eng->sm_h2)] dataType:MPSDataTypeFloat32];
            MPSGraphTensor* tW2 = [g constantWithData:[NSData dataWithBytes:W2.data() length:W2.size() * 4] shape:@[@(eng->sm_h2), @(eng->n_classes)] dataType:MPSDataTypeFloat32];
            MPSGraphTensor* tb2 = [g constantWithData:[NSData dataWithBytes:b2.data() length:b2.size() * 4] shape:@[@1, @(eng->n_classes)] dataType:MPSDataTypeFloat32];

            MPSGraphTensor* h0 = [g reLUWithTensor:[g additionWithPrimaryTensor:[g matrixMultiplicationWithPrimaryTensor:x secondaryTensor:tW0 name:nil] secondaryTensor:tb0 name:nil] name:nil];
            MPSGraphTensor* h1 = [g reLUWithTensor:[g additionWithPrimaryTensor:[g matrixMultiplicationWithPrimaryTensor:h0 secondaryTensor:tW1 name:nil] secondaryTensor:tb1 name:nil] name:nil];
            MPSGraphTensor* lg = [g additionWithPrimaryTensor:[g matrixMultiplicationWithPrimaryTensor:h1 secondaryTensor:tW2 name:nil] secondaryTensor:tb2 name:nil];
            MPSGraphTensor* pr = [g softMaxWithTensor:lg axis:1 name:@"sm_probs"];

            NSDictionary* feeds = @{x: [[MPSGraphShapedType alloc] initWithShape:@[@(SM_CAP), @(eng->sm_in)] dataType:MPSDataTypeFloat32]};
            eng->sm_exe = [g compileWithDevice:gdev feeds:feeds targetTensors:@[pr] targetOperations:nil compilationDescriptor:nil];
            if (!eng->sm_exe) { bmb_dv_engine_destroy(eng); return NM_PIPELINE; }

            eng->sm_in_buf = [eng->device newBufferWithLength:(size_t)SM_CAP * n_in * sizeof(float) options:MTLResourceStorageModeShared];
            eng->sm_out_buf = [eng->device newBufferWithLength:(size_t)SM_CAP * n_cls * sizeof(float) options:MTLResourceStorageModeShared];
            if (!eng->sm_in_buf || !eng->sm_out_buf) { bmb_dv_engine_destroy(eng); return NM_ALLOC; }
            eng->sm_in_td = [[MPSGraphTensorData alloc] initWithMTLBuffer:eng->sm_in_buf shape:@[@(SM_CAP), @(eng->sm_in)] dataType:MPSDataTypeFloat32];
            eng->sm_out_td = [[MPSGraphTensorData alloc] initWithMTLBuffer:eng->sm_out_buf shape:@[@(SM_CAP), @(eng->n_classes)] dataType:MPSDataTypeFloat32];
        }

        // 2. Parse and strictly validate Inception-v3 schedule (same SSA/stem/CONCAT/GAP/FC rules as CUDA)
        std::vector<DvOp> ops;
        int max_id = 0;
        {
            std::ifstream sf(schedule_path);
            if (!sf) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
            std::string line;
            while (std::getline(sf, line)) {
                if (line.empty()) continue;
                std::istringstream iss(line);
                DvOp op{};
                if (!(iss >> op.kind >> op.out_id) || op.out_id <= 0 || op.out_id > 1024) {
                    bmb_dv_engine_destroy(eng); return NM_INVALID;
                }
                if (op.out_id > max_id) max_id = op.out_id;
                if (op.kind == "CONV") {
                    int in0 = -1;
                    if (!(iss >> in0 >> op.widx >> op.sh >> op.sw >> op.same)
                        || in0 < 0 || op.widx < 0 || op.sh <= 0 || op.sw <= 0
                        || (op.same != 0 && op.same != 1)) {
                        bmb_dv_engine_destroy(eng); return NM_INVALID;
                    }
                    op.in_ids.push_back(in0);
                } else if (op.kind == "MAXPOOL" || op.kind == "AVGPOOL") {
                    int in0 = -1;
                    if (!(iss >> in0 >> op.kh >> op.kw >> op.sh >> op.sw >> op.same)
                        || in0 < 0 || op.kh <= 0 || op.kw <= 0 || op.sh <= 0 || op.sw <= 0
                        || (op.same != 0 && op.same != 1)) {
                        bmb_dv_engine_destroy(eng); return NM_INVALID;
                    }
                    op.in_ids.push_back(in0);
                } else if (op.kind == "CONCAT") {
                    int n = 0;
                    if (!(iss >> n) || n < 2 || n > 16) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
                    for (int i = 0; i < n; ++i) {
                        int x = -1;
                        if (!(iss >> x) || x < 0) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
                        op.in_ids.push_back(x);
                    }
                } else if (op.kind == "GAP" || op.kind == "FC") {
                    int in0 = -1;
                    if (!(iss >> in0) || in0 < 0) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
                    op.in_ids.push_back(in0);
                } else {
                    bmb_dv_engine_destroy(eng); return NM_INVALID;
                }
                std::string trailing;
                if (iss >> trailing) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
                ops.push_back(op);
            }
            if (ops.size() < 6 || max_id <= 0
                || ops[0].kind != "CONV" || ops[0].out_id != 1 || ops[0].in_ids[0] != 0
                || ops[0].widx != 0
                || ops[1].kind != "CONV" || ops[1].in_ids[0] != ops[0].out_id || ops[1].widx <= 0
                || ops[2].kind != "CONV" || ops[2].in_ids[0] != ops[1].out_id || ops[2].widx <= 0
                || ops[3].kind != "MAXPOOL" || ops[3].in_ids[0] != ops[2].out_id) {
                bmb_dv_engine_destroy(eng); return NM_INVALID;
            }
            const int stem_ids[3] = {ops[0].out_id, ops[1].out_id, ops[2].out_id};
            std::vector<bool> defined(max_id + 1, false);
            defined[0] = true;
            for (size_t oi = 0; oi < ops.size(); ++oi) {
                const auto& op = ops[oi];
                if (defined[op.out_id]) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
                for (int id : op.in_ids) {
                    if (id < 0 || id > max_id || !defined[id]) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
                    if (oi >= 4 && (id == 0 || id == stem_ids[0] || id == stem_ids[1] || id == stem_ids[2])) {
                        bmb_dv_engine_destroy(eng); return NM_INVALID;
                    }
                }
                if (oi >= 4 && op.kind == "CONV" && op.widx <= 0) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
                if (op.kind == "GAP" && oi != ops.size() - 2) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
                if (op.kind == "FC" && oi != ops.size() - 1) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
                defined[op.out_id] = true;
            }
            if (ops[ops.size() - 2].kind != "GAP"
                || ops[ops.size() - 1].kind != "FC"
                || ops[ops.size() - 1].in_ids[0] != ops[ops.size() - 2].out_id) {
                bmb_dv_engine_destroy(eng); return NM_INVALID;
            }
        }

        // 3. Load folded Conv2D+BN weights, infer shapes (to discover GAP channel count), then read FC head
        std::vector<DvConvW> weights;
        std::vector<float> h_fcW, h_fcb;
        std::vector<DvShape> shapes(max_id + 1, {0, 0, 0});
        size_t conv_weight_f16_bytes = 0;
        size_t graph_const_bytes = 0;
        int gap_c = 0;
        {
            FILE* wf = fopen(inc_weights_path, "rb");
            if (!wf) { bmb_dv_engine_destroy(eng); return NM_INVALID; }
            auto fail_wf = [&]() -> int {
                fclose(wf);
                bmb_dv_engine_destroy(eng);
                return NM_INVALID;
            };
            char magic[4];
            uint32_t n_conv = 0;
            if (fread(magic, 1, 4, wf) != 4 || memcmp(magic, "DV11", 4) != 0
                || fread(&n_conv, 4, 1, wf) != 1 || n_conv == 0 || n_conv > 256) {
                return fail_wf();
            }
            size_t persistent_bytes = sm_budget_bytes;
            weights.resize(n_conv);
            for (uint32_t i = 0; i < n_conv; ++i) {
                uint32_t d[4];
                if (fread(d, 4, 4, wf) != 4
                    || d[0] == 0 || d[0] > 4096 || d[1] == 0 || d[1] > 16
                    || d[2] == 0 || d[2] > 16 || d[3] == 0 || d[3] > 4096) {
                    return fail_wf();
                }
                auto& w = weights[i];
                w.co = (int)d[0]; w.kh = (int)d[1]; w.kw = (int)d[2]; w.ci = (int)d[3];
                size_t nw = (size_t)d[0] * d[1] * d[2] * d[3];
                size_t layer_f16_bytes = (nw + (size_t)d[0]) * 2;
                size_t tmp_f32_bytes = (nw + (size_t)d[0]) * 4;
                if (persistent_bytes + layer_f16_bytes + tmp_f32_bytes >= MAX_ENGINE_BYTES) {
                    return fail_wf();
                }
                persistent_bytes += layer_f16_bytes;
                conv_weight_f16_bytes += layer_f16_bytes;
                std::vector<float> hW(nw), hb(d[0]);
                if (fread(hW.data(), 4, nw, wf) != nw || fread(hb.data(), 4, d[0], wf) != d[0]) {
                    return fail_wf();
                }
                // Transpose OHWI [co, kh, kw, ci] -> HWIO [kh, kw, ci, co] in FP16
                w.w_hwio_f16.resize(nw);
                for (int co = 0; co < w.co; ++co)
                    for (int kh = 0; kh < w.kh; ++kh)
                        for (int kw = 0; kw < w.kw; ++kw)
                            for (int ci = 0; ci < w.ci; ++ci) {
                                size_t src = (((size_t)co * w.kh + kh) * w.kw + kw) * w.ci + ci;
                                size_t dst = (((size_t)kh * w.kw + kw) * w.ci + ci) * w.co + co;
                                w.w_hwio_f16[dst] = f32_to_f16_bits(hW[src]);
                            }
                w.b_f16.resize(w.co);
                for (int co = 0; co < w.co; ++co) w.b_f16[co] = f32_to_f16_bits(hb[co]);
            }

            // 4. Shape validation + unique CONCAT inputs + per-op constant budget
            shapes[0] = {eng->img_h, eng->img_w, eng->img_c};
            std::vector<bool> concat_used(max_id + 1, false);
            for (const auto& op : ops) {
                if (op.kind == "CONV") {
                    if (op.widx < 0 || (size_t)op.widx >= weights.size()) return fail_wf();
                    auto s = shapes[op.in_ids[0]];
                    const auto& w = weights[op.widx];
                    if (s.H <= 0 || s.W <= 0 || s.C != w.ci) return fail_wf();
                    int Ho = 0, Wo = 0;
                    if (!out_hw_pad(s.H, s.W, w.kh, w.kw, op.sh, op.sw, op.same, Ho, Wo)) return fail_wf();
                    shapes[op.out_id] = {Ho, Wo, w.co};
                    size_t const_b = (w.w_hwio_f16.size() + w.b_f16.size()) * 2u;
                    if (const_b > MAX_ENGINE_BYTES || graph_const_bytes + const_b >= MAX_ENGINE_BYTES) {
                        return fail_wf();
                    }
                    graph_const_bytes += const_b;
                } else if (op.kind == "MAXPOOL" || op.kind == "AVGPOOL") {
                    auto s = shapes[op.in_ids[0]];
                    if (s.H <= 0 || s.W <= 0 || s.C <= 0) return fail_wf();
                    int Ho = 0, Wo = 0;
                    if (!out_hw_pad(s.H, s.W, op.kh, op.kw, op.sh, op.sw, op.same, Ho, Wo)) return fail_wf();
                    shapes[op.out_id] = {Ho, Wo, s.C};
                } else if (op.kind == "CONCAT") {
                    auto s0 = shapes[op.in_ids[0]];
                    int cs = 0;
                    if (s0.H <= 0 || s0.W <= 0) return fail_wf();
                    for (int id : op.in_ids) {
                        if (concat_used[id] || shapes[id].H != s0.H || shapes[id].W != s0.W || shapes[id].C <= 0) {
                            return fail_wf();
                        }
                        concat_used[id] = true;
                        cs += shapes[id].C;
                        if (cs > 16384) return fail_wf();
                    }
                    shapes[op.out_id] = {s0.H, s0.W, cs};
                } else if (op.kind == "GAP") {
                    auto s = shapes[op.in_ids[0]];
                    if (s.H <= 0 || s.W <= 0 || s.C <= 0 || s.C > 8192) return fail_wf();
                    gap_c = s.C;
                    shapes[op.out_id] = {1, 1, s.C};
                } else if (op.kind == "FC") {
                    if (gap_c <= 0) return fail_wf();
                    shapes[op.out_id] = {1, 1, eng->n_classes};
                    size_t fc_const_b = ((size_t)gap_c * (size_t)eng->n_classes + (size_t)eng->n_classes) * sizeof(float);
                    if (graph_const_bytes + fc_const_b >= MAX_ENGINE_BYTES) return fail_wf();
                    graph_const_bytes += fc_const_b;
                }
            }
            if (gap_c <= 0 || weights[0].ci != eng->img_c || shapes[1].H <= 0 || shapes[1].W <= 0) {
                return fail_wf();
            }
            h_fcW.resize((size_t)eng->n_classes * (size_t)gap_c);
            h_fcb.resize((size_t)eng->n_classes);
            if (fread(h_fcW.data(), 4, h_fcW.size(), wf) != h_fcW.size()
                || fread(h_fcb.data(), 4, h_fcb.size(), wf) != h_fcb.size()
                || fgetc(wf) != EOF) {
                return fail_wf();
            }
            fclose(wf);
        }

        // Compute exact peak simultaneously live activation bytes per image across all branches,
        // and automatically halve `batch_size` down to 8 when needed to stay under ADR-0001's 512 MiB cap.
        size_t per_img_peak_act_bytes = 0;
        {
            std::vector<int> last_use(max_id + 1, -1);
            for (size_t oi = 0; oi < ops.size(); ++oi) {
                for (int id : ops[oi].in_ids) last_use[id] = (int)oi;
            }
            auto shape_f16_per_img = [](const DvShape& s) -> size_t {
                return (size_t)s.H * (size_t)s.W * (size_t)s.C * 2u;
            };
            size_t live = shape_f16_per_img(shapes[0]);
            per_img_peak_act_bytes = live;
            for (size_t oi = 0; oi < ops.size(); ++oi) {
                const auto& op = ops[oi];
                size_t out_b = (op.kind == "FC")
                    ? ((size_t)eng->n_classes * sizeof(float))
                    : shape_f16_per_img(shapes[op.out_id]);
                if (out_b > MAX_ENGINE_BYTES || live > MAX_ENGINE_BYTES - out_b) {
                    bmb_dv_engine_destroy(eng); return NM_INVALID;
                }
                live += out_b;
                if (live > per_img_peak_act_bytes) per_img_peak_act_bytes = live;
                for (int id : op.in_ids) {
                    if (last_use[id] == (int)oi) {
                        size_t in_b = shape_f16_per_img(shapes[id]);
                        live = (live >= in_b) ? (live - in_b) : 0;
                        last_use[id] = -1;
                    }
                }
            }
        }
        const size_t fc_host_bytes = (h_fcW.size() + h_fcb.size()) * sizeof(float);
        const size_t fixed_bytes = sm_budget_bytes + fc_host_bytes + conv_weight_f16_bytes + graph_const_bytes;
        if (fixed_bytes >= MAX_ENGINE_BYTES) {
            bmb_dv_engine_destroy(eng); return NM_INVALID;
        }
        int actual_batch = batch_size;
        for (;;) {
            size_t staging_b = 2u * (size_t)actual_batch * (eng->img_bytes + (size_t)eng->n_classes * sizeof(float));
            size_t act_b = (size_t)actual_batch * per_img_peak_act_bytes;
            if (staging_b < MAX_ENGINE_BYTES - fixed_bytes
                && act_b < MAX_ENGINE_BYTES - fixed_bytes - staging_b) {
                break;
            }
            if (actual_batch > 8) {
                // Preserve `actual_batch % 8 == 0` and `actual_batch >= 8` (matches CUDA & header contract).
                int next_batch = ((actual_batch / 2) / 8) * 8;
                if (next_batch < 8) next_batch = 8;
                if (next_batch < actual_batch) {
                    actual_batch = next_batch;
                    continue;
                }
            }
            bmb_dv_engine_destroy(eng);
            return NM_INVALID;
        }
        if (actual_batch != batch_size) {
            fprintf(stderr,
                    "[dv-metal] reduced batch_size %d -> %d to fit 512 MiB ADR-0001 budget (shape=%dx%dx%d)\n",
                    batch_size, actual_batch, eng->img_h, eng->img_w, eng->img_c);
        }
        eng->batch_size = actual_batch;

        // 5. Build and compile Inception-v3 MPSGraphExecutable (FP16 NHWC -> FP32 softmax)
        {
            MPSGraph* g = [MPSGraph new];
            MPSGraphTensor* x_u8 = [g placeholderWithShape:@[@(eng->batch_size), @(eng->img_h), @(eng->img_w), @(eng->img_c)]
                                                  dataType:MPSDataTypeUInt8
                                                      name:@"inc_u8"];
            MPSGraphTensor* x_f = [g castTensor:x_u8 toType:MPSDataTypeFloat16 name:@"x_f16"];
            MPSGraphTensor* c128 = [g constantWithScalar:128.0 dataType:MPSDataTypeFloat16];
            MPSGraphTensor* cinv = [g constantWithScalar:(1.0 / 128.0) dataType:MPSDataTypeFloat16];
            MPSGraphTensor* x_norm = [g multiplicationWithPrimaryTensor:[g subtractionWithPrimaryTensor:x_f secondaryTensor:c128 name:nil]
                                                        secondaryTensor:cinv name:@"x_norm"];

            std::vector<MPSGraphTensor*> T(max_id + 1, nil);
            T[0] = x_norm;
            for (const auto& op : ops) {
                if (op.kind == "CONV") {
                    const auto& w = weights[op.widx];
                    MPSGraphTensor* wt = [g constantWithData:[NSData dataWithBytes:w.w_hwio_f16.data() length:w.w_hwio_f16.size() * 2]
                                                       shape:@[@(w.kh), @(w.kw), @(w.ci), @(w.co)]
                                                    dataType:MPSDataTypeFloat16];
                    MPSGraphTensor* bt = [g constantWithData:[NSData dataWithBytes:w.b_f16.data() length:w.b_f16.size() * 2]
                                                       shape:@[@1, @1, @1, @(w.co)]
                                                    dataType:MPSDataTypeFloat16];
                    MPSGraphConvolution2DOpDescriptor* desc =
                        [MPSGraphConvolution2DOpDescriptor descriptorWithStrideInX:op.sw
                                                                        strideInY:op.sh
                                                                   dilationRateInX:1
                                                                   dilationRateInY:1
                                                                            groups:1
                                                                      paddingStyle:(op.same ? MPSGraphPaddingStyleTF_SAME : MPSGraphPaddingStyleTF_VALID)
                                                                        dataLayout:MPSGraphTensorNamedDataLayoutNHWC
                                                                     weightsLayout:MPSGraphTensorNamedDataLayoutHWIO];
                    MPSGraphTensor* c = [g convolution2DWithSourceTensor:T[op.in_ids[0]] weightsTensor:wt descriptor:desc name:nil];
                    MPSGraphTensor* cb = [g additionWithPrimaryTensor:c secondaryTensor:bt name:nil];
                    T[op.out_id] = [g reLUWithTensor:cb name:nil];
                } else if (op.kind == "MAXPOOL" || op.kind == "AVGPOOL") {
                    MPSGraphPooling2DOpDescriptor* desc =
                        [MPSGraphPooling2DOpDescriptor descriptorWithKernelWidth:op.kw
                                                                    kernelHeight:op.kh
                                                                       strideInX:op.sw
                                                                       strideInY:op.sh
                                                                    paddingStyle:(op.same ? MPSGraphPaddingStyleTF_SAME : MPSGraphPaddingStyleTF_VALID)
                                                                      dataLayout:MPSGraphTensorNamedDataLayoutNHWC];
                    if (op.kind == "MAXPOOL") {
                        T[op.out_id] = [g maxPooling2DWithSourceTensor:T[op.in_ids[0]] descriptor:desc name:nil];
                    } else {
                        desc.includeZeroPadToAverage = NO;
                        T[op.out_id] = [g avgPooling2DWithSourceTensor:T[op.in_ids[0]] descriptor:desc name:nil];
                    }
                } else if (op.kind == "CONCAT") {
                    NSMutableArray<MPSGraphTensor*>* arr = [NSMutableArray arrayWithCapacity:op.in_ids.size()];
                    for (int id : op.in_ids) [arr addObject:T[id]];
                    T[op.out_id] = [g concatTensors:arr dimension:3 name:nil];
                } else if (op.kind == "GAP") {
                    MPSGraphTensor* m = [g meanOfTensor:T[op.in_ids[0]] axes:@[@1, @2] name:nil];
                    T[op.out_id] = [g reshapeTensor:m withShape:@[@(eng->batch_size), @(gap_c)] name:nil];
                } else if (op.kind == "FC") {
                    MPSGraphTensor* x32 = [g castTensor:T[op.in_ids[0]] toType:MPSDataTypeFloat32 name:nil];
                    std::vector<float> fcT((size_t)gap_c * (size_t)eng->n_classes);
                    for (int c = 0; c < eng->n_classes; ++c)
                        for (int k = 0; k < gap_c; ++k)
                            fcT[(size_t)k * (size_t)eng->n_classes + (size_t)c] = h_fcW[(size_t)c * (size_t)gap_c + (size_t)k];
                    MPSGraphTensor* wf = [g constantWithData:[NSData dataWithBytes:fcT.data() length:fcT.size() * 4]
                                                       shape:@[@(gap_c), @(eng->n_classes)] dataType:MPSDataTypeFloat32];
                    MPSGraphTensor* bf = [g constantWithData:[NSData dataWithBytes:h_fcb.data() length:h_fcb.size() * 4]
                                                       shape:@[@1, @(eng->n_classes)] dataType:MPSDataTypeFloat32];
                    MPSGraphTensor* logits = [g additionWithPrimaryTensor:[g matrixMultiplicationWithPrimaryTensor:x32 secondaryTensor:wf name:nil]
                                                          secondaryTensor:bf name:nil];
                    T[op.out_id] = [g softMaxWithTensor:logits axis:1 name:@"inc_probs"];
                }
            }
            MPSGraphTensor* out_t = T[ops.back().out_id];
            NSDictionary* feeds = @{x_u8: [[MPSGraphShapedType alloc] initWithShape:@[@(eng->batch_size), @(eng->img_h), @(eng->img_w), @(eng->img_c)] dataType:MPSDataTypeUInt8]};
            eng->inc_exe = [g compileWithDevice:gdev feeds:feeds targetTensors:@[out_t] targetOperations:nil compilationDescriptor:nil];
            if (!eng->inc_exe) { bmb_dv_engine_destroy(eng); return NM_PIPELINE; }
        }

        for (int s = 0; s < 2; ++s) {
            eng->inc_in_buf[s] = [eng->device newBufferWithLength:(size_t)eng->batch_size * eng->img_bytes options:MTLResourceStorageModeShared];
            eng->inc_out_buf[s] = [eng->device newBufferWithLength:(size_t)eng->batch_size * (size_t)eng->n_classes * sizeof(float) options:MTLResourceStorageModeShared];
            if (!eng->inc_in_buf[s] || !eng->inc_out_buf[s]) { bmb_dv_engine_destroy(eng); return NM_ALLOC; }
            eng->inc_in_td[s] = [[MPSGraphTensorData alloc] initWithMTLBuffer:eng->inc_in_buf[s]
                                                                        shape:@[@(eng->batch_size), @(eng->img_h), @(eng->img_w), @(eng->img_c)]
                                                                     dataType:MPSDataTypeUInt8];
            eng->inc_out_td[s] = [[MPSGraphTensorData alloc] initWithMTLBuffer:eng->inc_out_buf[s]
                                                                         shape:@[@(eng->batch_size), @(eng->n_classes)]
                                                                      dataType:MPSDataTypeFloat32];
        }

        // Warmup 1 pass to initialize MPSGraph runtime pipelines cleanly before timing
        memset(eng->inc_in_buf[0].contents, 128, (size_t)eng->batch_size * eng->img_bytes);
        MPSCommandBuffer* warm = [MPSCommandBuffer commandBufferFromCommandQueue:eng->queue];
        [eng->inc_exe encodeToCommandBuffer:warm inputsArray:@[eng->inc_in_td[0]] resultsArray:@[eng->inc_out_td[0]] executionDescriptor:nil];
        [warm commit];
        [warm waitUntilCompleted];
        if (warm.status != MTLCommandBufferStatusCompleted) {
            bmb_dv_engine_destroy(eng);
            return NM_COMMAND;
        }

        *out = eng;
        return NM_OK;
    }
}

extern "C" int bmb_dv_engine_create(
    const char* sm_weights_path, const char* inc_weights_path,
    const char* schedule_path, int batch_size, bmb_dv_engine* out
) {
    if (!sm_weights_path) return NM_INVALID;
    const bmb_dv_model_spec wgs = {100, 221, 7, 3, 70, 750, 750};
    return bmb_dv_engine_create_ex(sm_weights_path, inc_weights_path, schedule_path, &wgs, batch_size, out);
}

extern "C" int bmb_dv_engine_batch_size(bmb_dv_engine eng) {
    return eng ? eng->batch_size : 0;
}

extern "C" int bmb_dv_engine_is_fp8(bmb_dv_engine eng) {
    (void)eng;
    return 0;
}

extern "C" int bmb_dv_small_model_batch(bmb_dv_engine eng, const float* feats, uint32_t n, float* out_probs) {
    if (!eng || !eng->has_small_model) return NM_INVALID;
    if (n == 0) return NM_OK;
    if (!feats || !out_probs) return NM_INVALID;
    const size_t n_in = (size_t)eng->sm_in;
    const size_t n_cls = (size_t)eng->n_classes;
    @autoreleasepool {
        for (uint32_t off = 0; off < n; off += (uint32_t)SM_CAP) {
            uint32_t chunk = std::min<uint32_t>((uint32_t)SM_CAP, n - off);
            float* dst = (float*)eng->sm_in_buf.contents;
            memcpy(dst, feats + (size_t)off * n_in, (size_t)chunk * n_in * sizeof(float));
            if (chunk < (uint32_t)SM_CAP) {
                memset(dst + (size_t)chunk * n_in, 0, (size_t)(SM_CAP - chunk) * n_in * sizeof(float));
            }
            MPSCommandBuffer* cb = [MPSCommandBuffer commandBufferFromCommandQueue:eng->queue];
            if (!cb) return NM_COMMAND;
            [eng->sm_exe encodeToCommandBuffer:cb
                                   inputsArray:@[eng->sm_in_td]
                                  resultsArray:@[eng->sm_out_td]
                           executionDescriptor:nil];
            [cb commit];
            [cb waitUntilCompleted];
            if (cb.status != MTLCommandBufferStatusCompleted) {
                NSLog(@"bmb-gpu: dv_small_model failed: %@", cb.error);
                return NM_COMMAND;
            }
            memcpy(out_probs + (size_t)off * n_cls, eng->sm_out_buf.contents, (size_t)chunk * n_cls * sizeof(float));
        }
        return NM_OK;
    }
}

extern "C" int bmb_dv_inception_submit(bmb_dv_engine eng, int slot, const uint8_t* u8_imgs) {
    if (!eng || (slot != 0 && slot != 1) || !u8_imgs) return NM_INVALID;
    @autoreleasepool {
        if (eng->inflight[slot]) {
            [eng->inflight[slot] waitUntilCompleted];
            eng->inflight[slot] = nil;
        }
        memcpy(eng->inc_in_buf[slot].contents, u8_imgs, (size_t)eng->batch_size * eng->img_bytes);
        MPSCommandBuffer* cb = [MPSCommandBuffer commandBufferFromCommandQueue:eng->queue];
        if (!cb) return NM_COMMAND;
        [eng->inc_exe encodeToCommandBuffer:cb
                                inputsArray:@[eng->inc_in_td[slot]]
                               resultsArray:@[eng->inc_out_td[slot]]
                        executionDescriptor:nil];
        [cb commit];
        eng->inflight[slot] = cb;
        return NM_OK;
    }
}

extern "C" int bmb_dv_inception_sync(bmb_dv_engine eng, int slot, float* out_probs) {
    if (!eng || (slot != 0 && slot != 1) || !out_probs) return NM_INVALID;
    @autoreleasepool {
        MPSCommandBuffer* cb = eng->inflight[slot];
        eng->inflight[slot] = nil;
        if (!cb) return NM_INVALID;
        [cb waitUntilCompleted];
        if (cb.status != MTLCommandBufferStatusCompleted) {
            NSLog(@"bmb-gpu: dv_inception failed: %@", cb.error);
            return NM_COMMAND;
        }
        memcpy(out_probs, eng->inc_out_buf[slot].contents, (size_t)eng->batch_size * (size_t)eng->n_classes * sizeof(float));
        return NM_OK;
    }
}
