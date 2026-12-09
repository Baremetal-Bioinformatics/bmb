// DeepVariant 1.10.0 GPU inference engine: Small Model MLP + Blackwell FP8-E4M3 Inception-v3.
//
// Zero TensorFlow, zero cuDNN: pure CUDA + cuBLASLt with 15/15 zero-copy strided CONCATs,
// fused im2col_u8_to_f16_conv0, L2-tiled stem (B_STEM=8), CUDA Graph capture, and
// double-buffered async submission for overlap with CPU pileup rendering.
#include "bmb_gpu.h"
#include <cuda_runtime.h>
#include <cublasLt.h>
#include <cuda_fp16.h>
#include <cuda_fp8.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <vector>
#include <string>
#include <fstream>
#include <sstream>
#include <algorithm>

namespace {

constexpr size_t IMG_BYTES = 100ULL * 221ULL * 7ULL;
constexpr int B_STEM = 8;
constexpr int SM_CHUNK = 200000;

__global__ void dv_mlp_layer_kernel(
    const float* __restrict__ X, const float* __restrict__ W, const float* __restrict__ b,
    float* __restrict__ Y, int N, int K, int M, bool relu
) {
    int col = blockIdx.y * blockDim.x + threadIdx.x;
    int row = blockIdx.x;
    if (row >= N || col >= M) return;
    const float* xr = X + (size_t)row * K;
    float acc = b[col];
    for (int k = 0; k < K; ++k) acc = fmaf(xr[k], W[(size_t)k * M + col], acc);
    if (relu && acc < 0.0f) acc = 0.0f;
    Y[(size_t)row * M + col] = acc;
}

__global__ void dv_softmax3_kernel(const float* __restrict__ logits, float* __restrict__ probs, int N) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= N) return;
    float l0 = logits[3 * i + 0], l1 = logits[3 * i + 1], l2 = logits[3 * i + 2];
    float m = fmaxf(l0, fmaxf(l1, l2));
    float e0 = expf(l0 - m), e1 = expf(l1 - m), e2 = expf(l2 - m);
    float inv = 1.0f / (e0 + e1 + e2);
    probs[3 * i + 0] = e0 * inv;
    probs[3 * i + 1] = e1 * inv;
    probs[3 * i + 2] = e2 * inv;
}

__global__ void dv_f32_to_f16_kernel(const float* __restrict__ in, __half* __restrict__ out, size_t n) {
    size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) out[i] = __float2half(in[i]);
}

__global__ void dv_f32_to_fp8_scaled(const float* __restrict__ in, __nv_fp8_e4m3* __restrict__ out, size_t n, float inv_scale) {
    size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) out[i] = __nv_fp8_e4m3(in[i] * inv_scale);
}

__global__ void dv_f16_to_fp8_scaled(const __half* __restrict__ in, __nv_fp8_e4m3* __restrict__ out, size_t n, float inv_scale) {
    size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) out[i] = __nv_fp8_e4m3(__half2float(in[i]) * inv_scale);
}

__global__ void dv_im2col_u8_to_f16_conv0(const uint8_t* __restrict__ in, __half* __restrict__ col, int B) {
    size_t row = ((size_t)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    int lane = threadIdx.x & 31;
    size_t n_rows = (size_t)B * 49 * 110;
    if (row >= n_rows) return;
    int wo = (int)(row % 110); size_t t = row / 110; int ho = (int)(t % 49); int b = (int)(t / 49);
    const uint8_t* src_b = in + (size_t)b * IMG_BYTES;
    __half* dst = col + row * 63;
    for (int k = lane; k < 63; k += 32) {
        int ci = k % 7, rem = k / 7, kw = rem % 3, kh = rem / 3;
        uint8_t u = src_b[((size_t)(ho * 2 + kh) * 221 + (wo * 2 + kw)) * 7 + ci];
        dst[k] = __float2half(((float)u - 128.0f) * (1.0f / 128.0f));
    }
}

__global__ void dv_im2col_nhwc_fp8_fast(
    const __nv_fp8_e4m3* __restrict__ in, __nv_fp8_e4m3* __restrict__ col,
    int B, int Hi, int Wi, int Ci, int Ho, int Wo, int kH, int kW, int sh, int sw, int padT, int padL
) {
    size_t row = ((size_t)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    int lane = threadIdx.x & 31;
    size_t n_rows = (size_t)B * Ho * Wo;
    if (row >= n_rows) return;
    int wo = (int)(row % Wo); size_t t = row / Wo; int ho = (int)(t % Ho); int b = (int)(t / Ho);
    size_t K = (size_t)kH * kW * Ci;
    __nv_fp8_e4m3* dst_row = col + row * K;
    const __nv_fp8_e4m3* src_b = in + (size_t)b * Hi * Wi * Ci;
    int ci16 = Ci >> 4, k_off = 0;
    for (int kh = 0; kh < kH; ++kh) {
        int hi = ho * sh - padT + kh; bool h_ok = (hi >= 0 && hi < Hi);
        for (int kw = 0; kw < kW; ++kw) {
            int wi = wo * sw - padL + kw;
            __nv_fp8_e4m3* dst = dst_row + k_off;
            if (h_ok && wi >= 0 && wi < Wi) {
                const uint4* s4 = reinterpret_cast<const uint4*>(src_b + ((size_t)hi * Wi + wi) * Ci);
                uint4* d4 = reinterpret_cast<uint4*>(dst);
                for (int c = lane; c < ci16; c += 32) d4[c] = s4[c];
            } else {
                uint4 z = make_uint4(0, 0, 0, 0);
                uint4* d4 = reinterpret_cast<uint4*>(dst);
                for (int c = lane; c < ci16; c += 32) d4[c] = z;
            }
            k_off += Ci;
        }
    }
}

__global__ void dv_pool_nhwc_fp8_strided(
    const __nv_fp8_e4m3* __restrict__ in, __nv_fp8_e4m3* __restrict__ out,
    int B, int Hi, int Wi, int C, int Ho, int Wo, int kH, int kW, int sh, int sw, int padT, int padL,
    int out_C, int out_c_off, bool is_max
) {
    size_t row = ((size_t)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    int lane = threadIdx.x & 31;
    size_t n_rows = (size_t)B * Ho * Wo;
    if (row >= n_rows) return;
    int wo = (int)(row % Wo); size_t t = row / Wo; int ho = (int)(t % Ho); int b = (int)(t / Ho);
    const __nv_fp8_e4m3* src_b = in + (size_t)b * Hi * Wi * C;
    __nv_fp8_e4m3* dst = out + row * out_C + out_c_off;
    int h0 = max(0, ho * sh - padT), h1 = min(Hi, ho * sh - padT + kH);
    int w0 = max(0, wo * sw - padL), w1 = min(Wi, wo * sw - padL + kW);
    int cnt = (h1 - h0) * (w1 - w0);
    if (is_max) {
        for (int c = lane; c < C; c += 32) {
            float best = -1e30f;
            for (int hi = h0; hi < h1; ++hi) {
                const __nv_fp8_e4m3* sr = src_b + (size_t)hi * Wi * C + c;
                for (int wi = w0; wi < w1; ++wi) best = fmaxf(best, float(sr[(size_t)wi * C]));
            }
            dst[c] = __nv_fp8_e4m3(best);
        }
    } else {
        float inv = (cnt > 0) ? (1.0f / (float)cnt) : 0.0f;
        for (int c = lane; c < C; c += 32) {
            float sum = 0.0f;
            for (int hi = h0; hi < h1; ++hi) {
                const __nv_fp8_e4m3* sr = src_b + (size_t)hi * Wi * C + c;
                for (int wi = w0; wi < w1; ++wi) sum += float(sr[(size_t)wi * C]);
            }
            dst[c] = __nv_fp8_e4m3(sum * inv);
        }
    }
}

__global__ void dv_gap_fc_softmax_fp8(
    const __nv_fp8_e4m3* __restrict__ in, const float* __restrict__ fc_W, const float* __restrict__ fc_b,
    float* __restrict__ probs, int B, int HW, int C
) {
    int b = blockIdx.x; if (b >= B) return;
    __shared__ float s0[256], s1[256], s2[256];
    int tid = threadIdx.x; float a0 = 0.0f, a1 = 0.0f, a2 = 0.0f;
    const __nv_fp8_e4m3* base = in + (size_t)b * HW * C;
    for (int c = tid; c < C; c += blockDim.x) {
        float mean = 0.0f;
        for (int p = 0; p < HW; ++p) mean += float(base[(size_t)p * C + c]);
        mean /= (float)HW;
        a0 += mean * fc_W[0 * C + c];
        a1 += mean * fc_W[1 * C + c];
        a2 += mean * fc_W[2 * C + c];
    }
    s0[tid] = a0; s1[tid] = a1; s2[tid] = a2; __syncthreads();
    for (int s = 128; s > 0; s >>= 1) {
        if (tid < s) { s0[tid] += s0[tid + s]; s1[tid] += s1[tid + s]; s2[tid] += s2[tid + s]; }
        __syncthreads();
    }
    if (tid == 0) {
        float l0 = s0[0] + fc_b[0], l1 = s1[0] + fc_b[1], l2 = s2[0] + fc_b[2];
        float m = fmaxf(l0, fmaxf(l1, l2));
        float e0 = expf(l0 - m), e1 = expf(l1 - m), e2 = expf(l2 - m);
        float inv = 1.0f / (e0 + e1 + e2);
        probs[3 * b + 0] = e0 * inv; probs[3 * b + 1] = e1 * inv; probs[3 * b + 2] = e2 * inv;
    }
}

struct Op { std::string kind; int out_id; std::vector<int> in_ids; int widx, kh, kw, sh, sw, same; };
struct ConvW { int co, kh, kw, ci; __half* dW16; __half* db16; __nv_fp8_e4m3* dW8; float w_scale; float* d_w_scale; };
struct Shape { int H, W, C; };
struct Alias { int root_id; int c_off; int root_C; };
struct LtPlan { cublasLtMatmulDesc_t opDesc; cublasLtMatrixLayout_t aDesc, bDesc, cDesc, dDesc; cublasLtMatmulAlgo_t algo; bool valid; bool use_fp8; };

static void out_hw_pad(int Hi, int Wi, int kH, int kW, int sh, int sw, int same, int& Ho, int& Wo, int& padT, int& padL) {
    if (same) {
        Ho = (Hi + sh - 1) / sh; Wo = (Wi + sw - 1) / sw;
        int pt = (Ho - 1) * sh + kH - Hi; if (pt < 0) pt = 0;
        int pl = (Wo - 1) * sw + kW - Wi; if (pl < 0) pl = 0;
        padT = pt / 2; padL = pl / 2;
    } else { Ho = (Hi - kH) / sh + 1; Wo = (Wi - kW) / sw + 1; padT = 0; padL = 0; }
}

} // namespace

struct bmb_dv_engine_s {
    int batch_size = 64;
    // Small Model MLP weights + scratch
    float *dW0 = nullptr, *db0 = nullptr, *dW1 = nullptr, *db1 = nullptr, *dW2 = nullptr, *db2 = nullptr;
    float *dX_sm = nullptr, *dH0_sm = nullptr, *dH1_sm = nullptr, *dLog_sm = nullptr, *dPr_sm = nullptr;
    // Inception-v3 weights + cuBLASLt plans + CUDA Graph
    cublasLtHandle_t lt = nullptr;
    void* d_ws = nullptr;
    size_t ws_bytes = 32ULL * 1024 * 1024;
    float* d_one = nullptr;
    std::vector<ConvW> weights;
    float *d_fcW = nullptr, *d_fcb = nullptr;
    uint8_t* d_u8 = nullptr;
    __half* d_col16_stem = nullptr;
    __half* d_buf1_16 = nullptr;
    std::vector<__nv_fp8_e4m3*> bufs8;
    __nv_fp8_e4m3* d_col8 = nullptr;
    float* d_probs = nullptr;
    std::vector<LtPlan> plans;
    cudaStream_t stream = nullptr;
    cudaGraph_t graph = nullptr;
    cudaGraphExec_t graph_exec = nullptr;
    // Pinned host staging slots for async double-buffered submission
    uint8_t* h_imgs[2] = {nullptr, nullptr};
    float*   h_probs[2] = {nullptr, nullptr};
    cudaEvent_t done_ev[2] = {nullptr, nullptr};
};

extern "C" void bmb_dv_engine_destroy(bmb_dv_engine eng) {
    if (!eng) return;
    if (eng->stream) cudaStreamSynchronize(eng->stream);
    for (int s = 0; s < 2; ++s) {
        if (eng->done_ev[s]) cudaEventDestroy(eng->done_ev[s]);
        if (eng->h_imgs[s]) cudaFreeHost(eng->h_imgs[s]);
        if (eng->h_probs[s]) cudaFreeHost(eng->h_probs[s]);
    }
    if (eng->graph_exec) cudaGraphExecDestroy(eng->graph_exec);
    if (eng->graph) cudaGraphDestroy(eng->graph);
    if (eng->stream) cudaStreamDestroy(eng->stream);
    for (auto& pl : eng->plans) {
        if (!pl.valid) continue;
        cublasLtMatrixLayoutDestroy(pl.aDesc);
        cublasLtMatrixLayoutDestroy(pl.bDesc);
        cublasLtMatrixLayoutDestroy(pl.cDesc);
        cublasLtMatrixLayoutDestroy(pl.dDesc);
        cublasLtMatmulDescDestroy(pl.opDesc);
    }
    for (auto* p : eng->bufs8) if (p) cudaFree(p);
    if (eng->d_col8) cudaFree(eng->d_col8);
    if (eng->d_probs) cudaFree(eng->d_probs);
    if (eng->d_u8) cudaFree(eng->d_u8);
    if (eng->d_col16_stem) cudaFree(eng->d_col16_stem);
    if (eng->d_buf1_16) cudaFree(eng->d_buf1_16);
    if (eng->d_fcW) cudaFree(eng->d_fcW);
    if (eng->d_fcb) cudaFree(eng->d_fcb);
    for (auto& w : eng->weights) {
        if (w.dW16) cudaFree(w.dW16);
        if (w.db16) cudaFree(w.db16);
        if (w.dW8) cudaFree(w.dW8);
        if (w.d_w_scale) cudaFree(w.d_w_scale);
    }
    if (eng->d_one) cudaFree(eng->d_one);
    if (eng->d_ws) cudaFree(eng->d_ws);
    if (eng->lt) cublasLtDestroy(eng->lt);
    if (eng->dW0) cudaFree(eng->dW0);
    if (eng->db0) cudaFree(eng->db0);
    if (eng->dW1) cudaFree(eng->dW1);
    if (eng->db1) cudaFree(eng->db1);
    if (eng->dW2) cudaFree(eng->dW2);
    if (eng->db2) cudaFree(eng->db2);
    if (eng->dX_sm) cudaFree(eng->dX_sm);
    if (eng->dH0_sm) cudaFree(eng->dH0_sm);
    if (eng->dH1_sm) cudaFree(eng->dH1_sm);
    if (eng->dLog_sm) cudaFree(eng->dLog_sm);
    if (eng->dPr_sm) cudaFree(eng->dPr_sm);
    delete eng;
}

#define DV_TRY_CUDA(x) do { cudaError_t _e = (x); if (_e != cudaSuccess) { bmb_dv_engine_destroy(eng); return (int)_e; } } while(0)
#define DV_TRY_LT(x) do { cublasStatus_t _s = (x); if (_s != CUBLAS_STATUS_SUCCESS) { bmb_dv_engine_destroy(eng); return 10000 + (int)_s; } } while(0)

extern "C" int bmb_dv_engine_create(
    const char* sm_weights_path, const char* inc_weights_path,
    const char* schedule_path, int batch_size, bmb_dv_engine* out
) {
    if (!sm_weights_path || !inc_weights_path || !schedule_path || !out) return (int)cudaErrorInvalidValue;
    if (batch_size <= 0 || batch_size > 256 || (batch_size % B_STEM) != 0) return (int)cudaErrorInvalidValue;

    auto* eng = new bmb_dv_engine_s();
    eng->batch_size = batch_size;
    const int BATCH = batch_size;

    constexpr size_t MAX_DEV_ALLOC_BYTES = 512ULL * 1024 * 1024;
    size_t dev_alloc_bytes = 0;
    auto check_peak_dev_bytes = [&](size_t extra_bytes) -> bool {
        return extra_bytes < MAX_DEV_ALLOC_BYTES && dev_alloc_bytes < MAX_DEV_ALLOC_BYTES - extra_bytes;
    };
    auto reserve_dev_bytes = [&](size_t bytes) -> bool {
        if (!check_peak_dev_bytes(bytes)) return false;
        dev_alloc_bytes += bytes;
        return true;
    };

    // 1. Load Small Model MLP weights
    {
        FILE* wf = fopen(sm_weights_path, "rb");
        if (!wf) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
        std::vector<float> W0(70 * 750), b0(750), W1(750 * 750), b1(750), W2(750 * 3), b2(3);
        bool ok = fread(W0.data(), 4, W0.size(), wf) == W0.size()
               && fread(b0.data(), 4, b0.size(), wf) == b0.size()
               && fread(W1.data(), 4, W1.size(), wf) == W1.size()
               && fread(b1.data(), 4, b1.size(), wf) == b1.size()
               && fread(W2.data(), 4, W2.size(), wf) == W2.size()
               && fread(b2.data(), 4, b2.size(), wf) == b2.size()
               && fgetc(wf) == EOF;
        fclose(wf);
        if (!ok) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
        constexpr int SM_CAP = 8192;
        size_t sm_bytes = (W0.size() + b0.size() + W1.size() + b1.size() + W2.size() + b2.size()) * 4
                        + (size_t)SM_CAP * (70 + 750 + 750 + 3 + 3) * 4;
        if (!reserve_dev_bytes(sm_bytes)) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
        DV_TRY_CUDA(cudaMalloc(&eng->dW0, W0.size() * 4));
        DV_TRY_CUDA(cudaMalloc(&eng->db0, b0.size() * 4));
        DV_TRY_CUDA(cudaMalloc(&eng->dW1, W1.size() * 4));
        DV_TRY_CUDA(cudaMalloc(&eng->db1, b1.size() * 4));
        DV_TRY_CUDA(cudaMalloc(&eng->dW2, W2.size() * 4));
        DV_TRY_CUDA(cudaMalloc(&eng->db2, b2.size() * 4));
        DV_TRY_CUDA(cudaMemcpy(eng->dW0, W0.data(), W0.size() * 4, cudaMemcpyHostToDevice));
        DV_TRY_CUDA(cudaMemcpy(eng->db0, b0.data(), b0.size() * 4, cudaMemcpyHostToDevice));
        DV_TRY_CUDA(cudaMemcpy(eng->dW1, W1.data(), W1.size() * 4, cudaMemcpyHostToDevice));
        DV_TRY_CUDA(cudaMemcpy(eng->db1, b1.data(), b1.size() * 4, cudaMemcpyHostToDevice));
        DV_TRY_CUDA(cudaMemcpy(eng->dW2, W2.data(), W2.size() * 4, cudaMemcpyHostToDevice));
        DV_TRY_CUDA(cudaMemcpy(eng->db2, b2.data(), b2.size() * 4, cudaMemcpyHostToDevice));
        // Small Model reusable scratch buffers (SM_CAP = 8192 -> ~49 MiB total; still <1 ms/contig).
        DV_TRY_CUDA(cudaMalloc(&eng->dX_sm,   (size_t)SM_CAP * 70 * 4));
        DV_TRY_CUDA(cudaMalloc(&eng->dH0_sm,  (size_t)SM_CAP * 750 * 4));
        DV_TRY_CUDA(cudaMalloc(&eng->dH1_sm,  (size_t)SM_CAP * 750 * 4));
        DV_TRY_CUDA(cudaMalloc(&eng->dLog_sm, (size_t)SM_CAP * 3 * 4));
        DV_TRY_CUDA(cudaMalloc(&eng->dPr_sm,  (size_t)SM_CAP * 3 * 4));
    }

    // 2. Parse and validate Inception-v3 schedule
    std::vector<Op> ops; int max_id = 0;
    {
        std::ifstream sf(schedule_path);
        if (!sf) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
        std::string line;
        while (std::getline(sf, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line); Op op{};
            if (!(iss >> op.kind >> op.out_id) || op.out_id <= 0 || op.out_id > 1024) {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            if (op.out_id > max_id) max_id = op.out_id;
            if (op.kind == "CONV") {
                int in0 = -1;
                if (!(iss >> in0 >> op.widx >> op.sh >> op.sw >> op.same) || in0 < 0 || op.widx < 0 || op.sh <= 0 || op.sw <= 0) {
                    bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
                }
                op.in_ids.push_back(in0);
            } else if (op.kind == "MAXPOOL" || op.kind == "AVGPOOL") {
                int in0 = -1;
                if (!(iss >> in0 >> op.kh >> op.kw >> op.sh >> op.sw >> op.same) || in0 < 0 || op.kh <= 0 || op.kw <= 0 || op.sh <= 0 || op.sw <= 0) {
                    bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
                }
                op.in_ids.push_back(in0);
            } else if (op.kind == "CONCAT") {
                int n = 0;
                if (!(iss >> n) || n < 2 || n > 16) {
                    bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
                }
                for (int i = 0; i < n; ++i) {
                    int x = -1;
                    if (!(iss >> x) || x < 0) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
                    op.in_ids.push_back(x);
                }
            } else if (op.kind == "GAP" || op.kind == "FC") {
                int in0 = -1;
                if (!(iss >> in0) || in0 < 0) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
                op.in_ids.push_back(in0);
            } else {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            ops.push_back(op);
        }
        if (ops.size() < 6 || max_id <= 0
            || ops[0].kind != "CONV" || ops[0].out_id != 1 || ops[0].in_ids[0] != 0
            || ops[0].widx != 0 || ops[0].sh != 2 || ops[0].sw != 2 || ops[0].same != 0
            || ops[1].kind != "CONV" || ops[1].in_ids[0] != ops[0].out_id || ops[1].widx <= 0
            || ops[2].kind != "CONV" || ops[2].in_ids[0] != ops[1].out_id || ops[2].widx <= 0
            || ops[3].kind != "MAXPOOL" || ops[3].in_ids[0] != ops[2].out_id) {
            bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
        }
        const int stem_tile_ids[3] = {ops[0].out_id, ops[1].out_id, ops[2].out_id};
        std::vector<bool> defined(max_id + 1, false);
        defined[0] = true;
        for (size_t oi = 0; oi < ops.size(); ++oi) {
            const auto& op = ops[oi];
            if (defined[op.out_id]) {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            for (int id : op.in_ids) {
                if (id < 0 || id > max_id || !defined[id]) {
                    bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
                }
                // Full-batch ops (oi >= 4) may never read unallocated input 0 or
                // tile-local stem scratch tensors overwritten each B_STEM tile.
                if (oi >= 4 && (id == 0 || id == stem_tile_ids[0] || id == stem_tile_ids[1] || id == stem_tile_ids[2])) {
                    bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
                }
            }
            if (oi >= 4 && op.kind == "CONV" && op.widx <= 0) {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            if (op.kind == "GAP" && oi != ops.size() - 2) {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            if (op.kind == "FC" && oi != ops.size() - 1) {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            defined[op.out_id] = true;
        }
        if (ops[ops.size() - 2].kind != "GAP"
            || ops[ops.size() - 1].kind != "FC"
            || ops[ops.size() - 1].in_ids[0] != ops[ops.size() - 2].out_id) {
            bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
        }
    }

    // 3. Load and validate folded Conv2D+BN weights + FC head
    {
        FILE* wf = fopen(inc_weights_path, "rb");
        if (!wf) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
        char magic[4]; uint32_t n_conv = 0;
        if (fread(magic, 1, 4, wf) != 4 || memcmp(magic, "DV11", 4) != 0
            || fread(&n_conv, 4, 1, wf) != 1 || n_conv == 0 || n_conv > 256) {
            fclose(wf); bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
        }
        eng->weights.resize(n_conv);
        for (uint32_t i = 0; i < n_conv; ++i) {
            uint32_t dims[4];
            if (fread(dims, 4, 4, wf) != 4
                || dims[0] == 0 || dims[0] > 4096 || dims[1] == 0 || dims[1] > 16
                || dims[2] == 0 || dims[2] > 16 || dims[3] == 0 || dims[3] > 4096) {
                fclose(wf); bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            auto& w = eng->weights[i];
            w.co = (int)dims[0]; w.kh = (int)dims[1]; w.kw = (int)dims[2]; w.ci = (int)dims[3];
            size_t nw = (size_t)dims[0] * dims[1] * dims[2] * dims[3];
            size_t w_dev_bytes = nw * 3 + (size_t)dims[0] * 2 + 4;
            size_t w_tmp_bytes = nw * 4 + (size_t)dims[0] * 4;
            if (!check_peak_dev_bytes(w_dev_bytes + w_tmp_bytes) || !reserve_dev_bytes(w_dev_bytes)) {
                fclose(wf); bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            std::vector<float> hW(nw), hb(dims[0]);
            if (fread(hW.data(), 4, nw, wf) != nw || fread(hb.data(), 4, dims[0], wf) != dims[0]) {
                fclose(wf); bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            float max_w = 1e-6f;
            for (float v : hW) max_w = fmaxf(max_w, fabsf(v));
            w.w_scale = max_w / 440.0f;
            float *tmpW = nullptr, *tmpb = nullptr;
            auto cleanup_tmp = [&]() { if (tmpW) cudaFree(tmpW); if (tmpb) cudaFree(tmpb); };
            cudaError_t ce = cudaMalloc(&tmpW, nw * 4);
            if (ce == cudaSuccess) ce = cudaMalloc(&tmpb, dims[0] * 4);
            if (ce == cudaSuccess) ce = cudaMalloc(&w.dW16, nw * 2);
            if (ce == cudaSuccess) ce = cudaMalloc(&w.db16, dims[0] * 2);
            if (ce == cudaSuccess) ce = cudaMalloc(&w.dW8, nw);
            if (ce == cudaSuccess) ce = cudaMalloc(&w.d_w_scale, 4);
            if (ce == cudaSuccess) ce = cudaMemcpy(tmpW, hW.data(), nw * 4, cudaMemcpyHostToDevice);
            if (ce == cudaSuccess) ce = cudaMemcpy(tmpb, hb.data(), dims[0] * 4, cudaMemcpyHostToDevice);
            if (ce == cudaSuccess) ce = cudaMemcpy(w.d_w_scale, &w.w_scale, 4, cudaMemcpyHostToDevice);
            if (ce == cudaSuccess) {
                dv_f32_to_f16_kernel<<<(nw + 255) / 256, 256>>>(tmpW, w.dW16, nw);
                dv_f32_to_f16_kernel<<<(dims[0] + 255) / 256, 256>>>(tmpb, w.db16, dims[0]);
                dv_f32_to_fp8_scaled<<<(nw + 255) / 256, 256>>>(tmpW, w.dW8, nw, 1.0f / w.w_scale);
                ce = cudaGetLastError();
                if (ce == cudaSuccess) ce = cudaDeviceSynchronize();
            }
            cleanup_tmp();
            if (ce != cudaSuccess) {
                fclose(wf); bmb_dv_engine_destroy(eng); return (int)ce;
            }
        }
        std::vector<float> h_fcW(3 * 2048), h_fcb(3);
        if (fread(h_fcW.data(), 4, h_fcW.size(), wf) != h_fcW.size() || fread(h_fcb.data(), 4, h_fcb.size(), wf) != h_fcb.size()) {
            fclose(wf); bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
        }
        fclose(wf);
        if (!reserve_dev_bytes((h_fcW.size() + h_fcb.size()) * 4)) {
            bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
        }
        DV_TRY_CUDA(cudaMalloc(&eng->d_fcW, h_fcW.size() * 4));
        DV_TRY_CUDA(cudaMalloc(&eng->d_fcb, h_fcb.size() * 4));
        DV_TRY_CUDA(cudaMemcpy(eng->d_fcW, h_fcW.data(), h_fcW.size() * 4, cudaMemcpyHostToDevice));
        DV_TRY_CUDA(cudaMemcpy(eng->d_fcb, h_fcb.data(), h_fcb.size() * 4, cudaMemcpyHostToDevice));
    }

    // 4. Shape inference + validation + zero-copy CONCAT aliasing
    std::vector<Shape> shapes(max_id + 1, {0, 0, 0});
    shapes[0] = {100, 221, 7};
    size_t max_col_bytes = 0;
    for (size_t oi = 0; oi < ops.size(); ++oi) {
        const auto& op = ops[oi];
        if (op.kind == "CONV") {
            if (op.widx < 0 || (size_t)op.widx >= eng->weights.size()) {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            auto s = shapes[op.in_ids[0]]; auto& w = eng->weights[op.widx];
            if (s.H <= 0 || s.W <= 0 || s.C != w.ci) {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            int Ho, Wo, pT, pL; out_hw_pad(s.H, s.W, w.kh, w.kw, op.sh, op.sw, op.same, Ho, Wo, pT, pL);
            if (Ho <= 0 || Wo <= 0) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
            shapes[op.out_id] = {Ho, Wo, w.co};
            if (oi >= 1 && (oi <= 2 || !(w.kh == 1 && w.kw == 1 && op.sh == 1 && op.sw == 1))) {
                size_t curB = (oi <= 3) ? (size_t)B_STEM : (size_t)BATCH;
                size_t col_b = curB * (size_t)Ho * (size_t)Wo * (size_t)w.kh * (size_t)w.kw * (size_t)w.ci;
                max_col_bytes = std::max(max_col_bytes, col_b);
            }
        } else if (op.kind == "MAXPOOL" || op.kind == "AVGPOOL") {
            auto s = shapes[op.in_ids[0]]; int Ho, Wo, pT, pL;
            if (s.H <= 0 || s.W <= 0 || s.C <= 0) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
            out_hw_pad(s.H, s.W, op.kh, op.kw, op.sh, op.sw, op.same, Ho, Wo, pT, pL);
            if (Ho <= 0 || Wo <= 0) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
            shapes[op.out_id] = {Ho, Wo, s.C};
        } else if (op.kind == "CONCAT") {
            auto s0 = shapes[op.in_ids[0]]; int cs = 0;
            if (s0.H <= 0 || s0.W <= 0) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
            for (int id : op.in_ids) {
                if (shapes[id].H != s0.H || shapes[id].W != s0.W || shapes[id].C <= 0) {
                    bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
                }
                cs += shapes[id].C;
            }
            shapes[op.out_id] = {s0.H, s0.W, cs};
        } else if (op.kind == "GAP") {
            auto s = shapes[op.in_ids[0]];
            if (s.H <= 0 || s.W <= 0 || s.C != 2048) { bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
            shapes[op.out_id] = {1, 1, s.C};
        } else if (op.kind == "FC") {
            shapes[op.out_id] = {1, 1, 3};
        }
    }
    if (shapes[1].H != 49 || shapes[1].W != 110 || shapes[1].C != 32
        || eng->weights[0].co != 32 || eng->weights[0].kh != 3
        || eng->weights[0].kw != 3 || eng->weights[0].ci != 7) {
        bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
    }
    std::vector<Alias> alias(max_id + 1);
    std::vector<bool> concat_aliased(max_id + 1, false);
    for (int i = 0; i <= max_id; ++i) alias[i] = {i, 0, shapes[i].C};
    for (int oi = (int)ops.size() - 1; oi >= 0; --oi) {
        const auto& op = ops[oi]; if (op.kind != "CONCAT") continue;
        auto dst = alias[op.out_id]; int coff = dst.c_off;
        for (int id : op.in_ids) {
            if (concat_aliased[id]) {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            concat_aliased[id] = true;
            alias[id] = {dst.root_id, coff, dst.root_C};
            coff += shapes[id].C;
        }
    }
    // Verify stem tensors are unaliased and every non-CONCAT consumer reads a contiguous tensor.
    for (size_t oi = 0; oi <= 3; ++oi) {
        if (alias[ops[oi].out_id].root_id != ops[oi].out_id || alias[ops[oi].out_id].c_off != 0) {
            bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
        }
        if (oi >= 1 && (alias[ops[oi].in_ids[0]].root_id != ops[oi].in_ids[0] || alias[ops[oi].in_ids[0]].c_off != 0)) {
            bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
        }
    }
    for (size_t oi = 4; oi < ops.size(); ++oi) {
        const auto& op = ops[oi];
        if (op.kind == "CONV" || op.kind == "MAXPOOL" || op.kind == "AVGPOOL" || op.kind == "GAP") {
            int in_id = op.in_ids[0];
            auto al_in = alias[in_id];
            if (al_in.c_off != 0 || al_in.root_C != shapes[in_id].C) {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
            if (op.kind == "GAP" && shapes[in_id].C != 2048) {
                bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
            }
        }
    }

    // 5. Enforce ADR-0001 < 512 MiB per-engine budget (device activations + pinned staging slots)
    const size_t pinned_staging_bytes = 2ULL * ((size_t)BATCH * IMG_BYTES + (size_t)BATCH * 3 * 4);
    const size_t fixed_act_bytes = eng->ws_bytes
        + 4
        + (size_t)BATCH * IMG_BYTES
        + (size_t)B_STEM * 49 * 110 * 63 * 2
        + (size_t)B_STEM * 49 * 110 * 32 * 2
        + max_col_bytes
        + (size_t)BATCH * 3 * 4
        + pinned_staging_bytes;
    if (!reserve_dev_bytes(fixed_act_bytes)) {
        bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
    }
    std::vector<size_t> buf_bytes(max_id + 1, 0);
    for (int i = 1; i <= max_id; ++i) if (alias[i].root_id == i) {
        size_t curB = (i == ops[0].out_id || i == ops[1].out_id || i == ops[2].out_id)
            ? (size_t)B_STEM : (size_t)BATCH;
        size_t n = curB * (size_t)shapes[i].H * (size_t)shapes[i].W * (size_t)shapes[i].C;
        if (n > 0 && !reserve_dev_bytes(n)) {
            bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue;
        }
        buf_bytes[i] = n;
    }

    // Allocate activation buffers + cuBLASLt plans + autotune + CUDA Graph capture
    DV_TRY_LT(cublasLtCreate(&eng->lt));
    DV_TRY_CUDA(cudaMalloc(&eng->d_ws, eng->ws_bytes));
    float one_f = 1.0f;
    DV_TRY_CUDA(cudaMalloc(&eng->d_one, 4));
    DV_TRY_CUDA(cudaMemcpy(eng->d_one, &one_f, 4, cudaMemcpyHostToDevice));
    DV_TRY_CUDA(cudaMalloc(&eng->d_u8, (size_t)BATCH * IMG_BYTES));
    DV_TRY_CUDA(cudaMalloc(&eng->d_col16_stem, (size_t)B_STEM * 49 * 110 * 63 * 2));
    DV_TRY_CUDA(cudaMalloc(&eng->d_buf1_16, (size_t)B_STEM * 49 * 110 * 32 * 2));
    eng->bufs8.assign(max_id + 1, nullptr);
    for (int i = 1; i <= max_id; ++i) if (buf_bytes[i] > 0) {
        DV_TRY_CUDA(cudaMalloc(&eng->bufs8[i], buf_bytes[i]));
    }
    if (max_col_bytes > 0) DV_TRY_CUDA(cudaMalloc(&eng->d_col8, max_col_bytes));
    DV_TRY_CUDA(cudaMalloc(&eng->d_probs, (size_t)BATCH * 3 * 4));
    DV_TRY_CUDA(cudaStreamCreateWithFlags(&eng->stream, cudaStreamNonBlocking));

    cudaEvent_t ev0 = nullptr, ev1 = nullptr;
    cublasLtMatmulPreference_t pref = nullptr;
    auto cleanup_tune = [&]() {
        if (pref) { cublasLtMatmulPreferenceDestroy(pref); pref = nullptr; }
        if (ev0) { cudaEventDestroy(ev0); ev0 = nullptr; }
        if (ev1) { cudaEventDestroy(ev1); ev1 = nullptr; }
    };
    #define DV_TRY_CUDA_T(x) do { cudaError_t _e = (x); if (_e != cudaSuccess) { cleanup_tune(); bmb_dv_engine_destroy(eng); return (int)_e; } } while(0)
    #define DV_TRY_LT_T(x) do { cublasStatus_t _s = (x); if (_s != CUBLAS_STATUS_SUCCESS) { cleanup_tune(); bmb_dv_engine_destroy(eng); return 10000 + (int)_s; } } while(0)

    DV_TRY_CUDA_T(cudaEventCreate(&ev0));
    DV_TRY_CUDA_T(cudaEventCreate(&ev1));

    eng->plans.resize(ops.size());
    DV_TRY_LT_T(cublasLtMatmulPreferenceCreate(&pref));
    DV_TRY_LT_T(cublasLtMatmulPreferenceSetAttribute(pref, CUBLASLT_MATMUL_PREF_MAX_WORKSPACE_BYTES, &eng->ws_bytes, sizeof(eng->ws_bytes)));

    for (size_t oi = 0; oi < ops.size(); ++oi) {
        eng->plans[oi].valid = false;
        const auto& op = ops[oi]; if (op.kind != "CONV") continue;
        auto si = shapes[op.in_ids[0]]; auto& w = eng->weights[op.widx]; auto al_out = alias[op.out_id];
        int Ho, Wo, pT, pL; out_hw_pad(si.H, si.W, w.kh, w.kw, op.sh, op.sw, op.same, Ho, Wo, pT, pL);
        int curB = (oi <= 3) ? B_STEM : BATCH, K = w.kh * w.kw * w.ci, N_rows = curB * Ho * Wo, ldc = al_out.root_C;
        bool fp8_layer = (op.widx > 0);
        eng->plans[oi].use_fp8 = fp8_layer;
        DV_TRY_LT_T(cublasLtMatmulDescCreate(&eng->plans[oi].opDesc, CUBLAS_COMPUTE_32F, CUDA_R_32F));
        cublasOperation_t opA = CUBLAS_OP_T, opB = CUBLAS_OP_N;
        DV_TRY_LT_T(cublasLtMatmulDescSetAttribute(eng->plans[oi].opDesc, CUBLASLT_MATMUL_DESC_TRANSA, &opA, sizeof(opA)));
        DV_TRY_LT_T(cublasLtMatmulDescSetAttribute(eng->plans[oi].opDesc, CUBLASLT_MATMUL_DESC_TRANSB, &opB, sizeof(opB)));
        cublasLtEpilogue_t epi = CUBLASLT_EPILOGUE_RELU_BIAS;
        DV_TRY_LT_T(cublasLtMatmulDescSetAttribute(eng->plans[oi].opDesc, CUBLASLT_MATMUL_DESC_EPILOGUE, &epi, sizeof(epi)));
        DV_TRY_LT_T(cublasLtMatmulDescSetAttribute(eng->plans[oi].opDesc, CUBLASLT_MATMUL_DESC_BIAS_POINTER, &w.db16, sizeof(w.db16)));
        if (fp8_layer) {
            cudaDataType_t btype = CUDA_R_16F;
            DV_TRY_LT_T(cublasLtMatmulDescSetAttribute(eng->plans[oi].opDesc, CUBLASLT_MATMUL_DESC_BIAS_DATA_TYPE, &btype, sizeof(btype)));
            DV_TRY_LT_T(cublasLtMatmulDescSetAttribute(eng->plans[oi].opDesc, CUBLASLT_MATMUL_DESC_A_SCALE_POINTER, &w.d_w_scale, sizeof(w.d_w_scale)));
            DV_TRY_LT_T(cublasLtMatmulDescSetAttribute(eng->plans[oi].opDesc, CUBLASLT_MATMUL_DESC_B_SCALE_POINTER, &eng->d_one, sizeof(eng->d_one)));
            DV_TRY_LT_T(cublasLtMatmulDescSetAttribute(eng->plans[oi].opDesc, CUBLASLT_MATMUL_DESC_D_SCALE_POINTER, &eng->d_one, sizeof(eng->d_one)));
            int8_t fast_acc = 1;
            DV_TRY_LT_T(cublasLtMatmulDescSetAttribute(eng->plans[oi].opDesc, CUBLASLT_MATMUL_DESC_FAST_ACCUM, &fast_acc, sizeof(fast_acc)));
            DV_TRY_LT_T(cublasLtMatrixLayoutCreate(&eng->plans[oi].aDesc, CUDA_R_8F_E4M3, K, w.co, K));
            DV_TRY_LT_T(cublasLtMatrixLayoutCreate(&eng->plans[oi].bDesc, CUDA_R_8F_E4M3, K, N_rows, K));
            DV_TRY_LT_T(cublasLtMatrixLayoutCreate(&eng->plans[oi].cDesc, CUDA_R_16F, w.co, N_rows, ldc));
            DV_TRY_LT_T(cublasLtMatrixLayoutCreate(&eng->plans[oi].dDesc, CUDA_R_8F_E4M3, w.co, N_rows, ldc));
        } else {
            DV_TRY_LT_T(cublasLtMatrixLayoutCreate(&eng->plans[oi].aDesc, CUDA_R_16F, K, w.co, K));
            DV_TRY_LT_T(cublasLtMatrixLayoutCreate(&eng->plans[oi].bDesc, CUDA_R_16F, K, N_rows, K));
            DV_TRY_LT_T(cublasLtMatrixLayoutCreate(&eng->plans[oi].cDesc, CUDA_R_16F, w.co, N_rows, ldc));
            DV_TRY_LT_T(cublasLtMatrixLayoutCreate(&eng->plans[oi].dDesc, CUDA_R_16F, w.co, N_rows, ldc));
        }
        cublasLtMatmulHeuristicResult_t res[8]; int nres = 0;
        DV_TRY_LT_T(cublasLtMatmulAlgoGetHeuristic(eng->lt, eng->plans[oi].opDesc, eng->plans[oi].aDesc, eng->plans[oi].bDesc, eng->plans[oi].cDesc, eng->plans[oi].dDesc, pref, 8, res, &nres));
        if (nres <= 0) { cleanup_tune(); bmb_dv_engine_destroy(eng); return (int)cudaErrorInvalidValue; }
        int best_k = 0;
        if (nres > 1) {
            float best_ms = 1e9f, alpha = 1.0f, beta = 0.0f;
            bool needs_im2col = !(w.kh == 1 && w.kw == 1 && op.sh == 1 && op.sw == 1);
            auto al_in = alias[op.in_ids[0]];
            void* Wp = fp8_layer ? (void*)w.dW8 : (void*)w.dW16;
            void* Xp = !fp8_layer ? (void*)eng->d_col16_stem
                     : needs_im2col ? (void*)eng->d_col8
                     : (void*)(eng->bufs8[al_in.root_id] + al_in.c_off);
            void* Yp = fp8_layer ? (void*)(eng->bufs8[al_out.root_id] + al_out.c_off) : (void*)eng->d_buf1_16;
            void* Cp = fp8_layer ? nullptr : Yp;
            for (int k = 0; k < std::min(nres, 4); ++k) {
                if (cublasLtMatmul(eng->lt, eng->plans[oi].opDesc, &alpha, Wp, eng->plans[oi].aDesc, Xp, eng->plans[oi].bDesc, &beta, Cp, eng->plans[oi].cDesc, Yp, eng->plans[oi].dDesc, &res[k].algo, eng->d_ws, eng->ws_bytes, eng->stream) != CUBLAS_STATUS_SUCCESS) continue;
                cudaEventRecord(ev0, eng->stream);
                for (int rep = 0; rep < 2; ++rep)
                    cublasLtMatmul(eng->lt, eng->plans[oi].opDesc, &alpha, Wp, eng->plans[oi].aDesc, Xp, eng->plans[oi].bDesc, &beta, Cp, eng->plans[oi].cDesc, Yp, eng->plans[oi].dDesc, &res[k].algo, eng->d_ws, eng->ws_bytes, eng->stream);
                cudaEventRecord(ev1, eng->stream);
                cudaEventSynchronize(ev1);
                float ms = 0; cudaEventElapsedTime(&ms, ev0, ev1);
                if (ms < best_ms) { best_ms = ms; best_k = k; }
            }
        }
        eng->plans[oi].algo = res[best_k].algo;
        eng->plans[oi].valid = true;
    }
    cleanup_tune();
    #undef DV_TRY_CUDA_T
    #undef DV_TRY_LT_T

    auto enqueue_graph = [&](cudaStream_t st) -> cublasStatus_t {
        float alpha = 1.0f, beta = 0.0f;
        for (int b0 = 0; b0 < BATCH; b0 += B_STEM) {
            dv_im2col_u8_to_f16_conv0<<<(B_STEM * 49 * 110 + 7) / 8, 256, 0, st>>>(eng->d_u8 + (size_t)b0 * IMG_BYTES, eng->d_col16_stem, B_STEM);
            cublasStatus_t s = cublasLtMatmul(eng->lt, eng->plans[0].opDesc, &alpha, eng->weights[0].dW16, eng->plans[0].aDesc, eng->d_col16_stem, eng->plans[0].bDesc,
                                              &beta, eng->d_buf1_16, eng->plans[0].cDesc, eng->d_buf1_16, eng->plans[0].dDesc, &eng->plans[0].algo, eng->d_ws, eng->ws_bytes, st);
            if (s != CUBLAS_STATUS_SUCCESS) return s;
            size_t n1 = (size_t)B_STEM * 49 * 110 * 32;
            dv_f16_to_fp8_scaled<<<(n1 + 255) / 256, 256, 0, st>>>(eng->d_buf1_16, eng->bufs8[1], n1, 1.0f);
            for (size_t oi = 1; oi <= 2; ++oi) {
                const auto& op = ops[oi]; auto si = shapes[op.in_ids[0]]; auto& w = eng->weights[op.widx];
                int Ho, Wo, pT, pL; out_hw_pad(si.H, si.W, w.kh, w.kw, op.sh, op.sw, op.same, Ho, Wo, pT, pL);
                dv_im2col_nhwc_fp8_fast<<<(B_STEM * Ho * Wo + 7) / 8, 256, 0, st>>>(eng->bufs8[op.in_ids[0]], eng->d_col8, B_STEM, si.H, si.W, si.C, Ho, Wo, w.kh, w.kw, op.sh, op.sw, pT, pL);
                s = cublasLtMatmul(eng->lt, eng->plans[oi].opDesc, &alpha, w.dW8, eng->plans[oi].aDesc, eng->d_col8, eng->plans[oi].bDesc, &beta, nullptr, eng->plans[oi].cDesc, eng->bufs8[op.out_id], eng->plans[oi].dDesc, &eng->plans[oi].algo, eng->d_ws, eng->ws_bytes, st);
                if (s != CUBLAS_STATUS_SUCCESS) return s;
            }
            const auto& op3 = ops[3]; auto si3 = shapes[op3.in_ids[0]]; int Ho3, Wo3, pT3, pL3;
            out_hw_pad(si3.H, si3.W, op3.kh, op3.kw, op3.sh, op3.sw, op3.same, Ho3, Wo3, pT3, pL3);
            dv_pool_nhwc_fp8_strided<<<(B_STEM * Ho3 * Wo3 + 7) / 8, 256, 0, st>>>(eng->bufs8[op3.in_ids[0]], eng->bufs8[op3.out_id] + (size_t)b0 * Ho3 * Wo3 * si3.C, B_STEM, si3.H, si3.W, si3.C, Ho3, Wo3, op3.kh, op3.kw, op3.sh, op3.sw, pT3, pL3, si3.C, 0, true);
        }
        for (size_t oi = 4; oi < ops.size(); ++oi) {
            const auto& op = ops[oi];
            if (op.kind == "CONV") {
                auto si = shapes[op.in_ids[0]]; auto& w = eng->weights[op.widx];
                auto al_in = alias[op.in_ids[0]], al_out = alias[op.out_id];
                int Ho, Wo, pT, pL; out_hw_pad(si.H, si.W, w.kh, w.kw, op.sh, op.sw, op.same, Ho, Wo, pT, pL);
                __nv_fp8_e4m3* Xmat = eng->bufs8[al_in.root_id] + al_in.c_off;
                if (!(w.kh == 1 && w.kw == 1 && op.sh == 1 && op.sw == 1)) {
                    dv_im2col_nhwc_fp8_fast<<<(BATCH * Ho * Wo + 7) / 8, 256, 0, st>>>(Xmat, eng->d_col8, BATCH, si.H, si.W, si.C, Ho, Wo, w.kh, w.kw, op.sh, op.sw, pT, pL);
                    Xmat = eng->d_col8;
                }
                __nv_fp8_e4m3* Ymat = eng->bufs8[al_out.root_id] + al_out.c_off;
                cublasStatus_t s = cublasLtMatmul(eng->lt, eng->plans[oi].opDesc, &alpha, w.dW8, eng->plans[oi].aDesc, Xmat, eng->plans[oi].bDesc, &beta, nullptr, eng->plans[oi].cDesc, Ymat, eng->plans[oi].dDesc, &eng->plans[oi].algo, eng->d_ws, eng->ws_bytes, st);
                if (s != CUBLAS_STATUS_SUCCESS) return s;
            } else if (op.kind == "MAXPOOL" || op.kind == "AVGPOOL") {
                auto si = shapes[op.in_ids[0]]; auto al_in = alias[op.in_ids[0]], al_out = alias[op.out_id];
                int Ho, Wo, pT, pL; out_hw_pad(si.H, si.W, op.kh, op.kw, op.sh, op.sw, op.same, Ho, Wo, pT, pL);
                dv_pool_nhwc_fp8_strided<<<(BATCH * Ho * Wo + 7) / 8, 256, 0, st>>>(eng->bufs8[al_in.root_id] + al_in.c_off, eng->bufs8[al_out.root_id], BATCH, si.H, si.W, si.C, Ho, Wo, op.kh, op.kw, op.sh, op.sw, pT, pL, al_out.root_C, al_out.c_off, op.kind == "MAXPOOL");
            } else if (op.kind == "GAP") {
                auto si = shapes[op.in_ids[0]]; auto al_in = alias[op.in_ids[0]];
                dv_gap_fc_softmax_fp8<<<BATCH, 256, 0, st>>>(eng->bufs8[al_in.root_id], eng->d_fcW, eng->d_fcb, eng->d_probs, BATCH, si.H * si.W, si.C);
            }
        }
        return CUBLAS_STATUS_SUCCESS;
    };

    DV_TRY_CUDA(cudaMemset(eng->d_u8, 0, (size_t)BATCH * IMG_BYTES));
    DV_TRY_LT(enqueue_graph(eng->stream));
    DV_TRY_CUDA(cudaGetLastError());
    DV_TRY_CUDA(cudaStreamSynchronize(eng->stream));
    DV_TRY_CUDA(cudaStreamBeginCapture(eng->stream, cudaStreamCaptureModeGlobal));
    DV_TRY_LT(enqueue_graph(eng->stream));
    DV_TRY_CUDA(cudaGetLastError());
    DV_TRY_CUDA(cudaStreamEndCapture(eng->stream, &eng->graph));
    DV_TRY_CUDA(cudaGraphInstantiate(&eng->graph_exec, eng->graph, nullptr, nullptr, 0));

    for (int s = 0; s < 2; ++s) {
        DV_TRY_CUDA(cudaMallocHost(&eng->h_imgs[s], (size_t)BATCH * IMG_BYTES));
        DV_TRY_CUDA(cudaMallocHost(&eng->h_probs[s], (size_t)BATCH * 3 * 4));
        DV_TRY_CUDA(cudaEventCreateWithFlags(&eng->done_ev[s], cudaEventDisableTiming));
    }

    *out = eng;
    return 0;
}

extern "C" int bmb_dv_engine_batch_size(bmb_dv_engine eng) {
    return eng ? eng->batch_size : 0;
}

extern "C" int bmb_dv_small_model_batch(bmb_dv_engine eng, const float* feats, uint32_t n, float* out_probs) {
    if (n == 0) return 0;
    if (!eng || !feats || !out_probs) return (int)cudaErrorInvalidValue;
    constexpr uint32_t SM_CAP = 8192;
    for (uint32_t base = 0; base < n; base += SM_CAP) {
        uint32_t cur = std::min(SM_CAP, n - base);
        cudaError_t e = cudaMemcpyAsync(eng->dX_sm, feats + (size_t)base * 70, (size_t)cur * 70 * 4, cudaMemcpyHostToDevice, eng->stream);
        if (e != cudaSuccess) return (int)e;
        dv_mlp_layer_kernel<<<dim3(cur, (750 + 255) / 256), 256, 0, eng->stream>>>(eng->dX_sm, eng->dW0, eng->db0, eng->dH0_sm, (int)cur, 70, 750, true);
        dv_mlp_layer_kernel<<<dim3(cur, (750 + 255) / 256), 256, 0, eng->stream>>>(eng->dH0_sm, eng->dW1, eng->db1, eng->dH1_sm, (int)cur, 750, 750, true);
        dv_mlp_layer_kernel<<<dim3(cur, 1), 32, 0, eng->stream>>>(eng->dH1_sm, eng->dW2, eng->db2, eng->dLog_sm, (int)cur, 750, 3, false);
        dv_softmax3_kernel<<<(cur + 255) / 256, 256, 0, eng->stream>>>(eng->dLog_sm, eng->dPr_sm, (int)cur);
        e = cudaGetLastError();
        if (e != cudaSuccess) return (int)e;
        e = cudaMemcpyAsync(out_probs + (size_t)base * 3, eng->dPr_sm, (size_t)cur * 3 * 4, cudaMemcpyDeviceToHost, eng->stream);
        if (e != cudaSuccess) return (int)e;
        e = cudaStreamSynchronize(eng->stream);
        if (e != cudaSuccess) return (int)e;
    }
    return 0;
}

extern "C" int bmb_dv_inception_submit(bmb_dv_engine eng, int slot, const uint8_t* u8_imgs) {
    if (!eng || !u8_imgs || slot < 0 || slot > 1) return (int)cudaErrorInvalidValue;
    const size_t bytes = (size_t)eng->batch_size * IMG_BYTES;
    memcpy(eng->h_imgs[slot], u8_imgs, bytes);
    cudaError_t e = cudaMemcpyAsync(eng->d_u8, eng->h_imgs[slot], bytes, cudaMemcpyHostToDevice, eng->stream);
    if (e != cudaSuccess) return (int)e;
    e = cudaGraphLaunch(eng->graph_exec, eng->stream);
    if (e != cudaSuccess) return (int)e;
    e = cudaMemcpyAsync(eng->h_probs[slot], eng->d_probs, (size_t)eng->batch_size * 3 * 4, cudaMemcpyDeviceToHost, eng->stream);
    if (e != cudaSuccess) return (int)e;
    e = cudaEventRecord(eng->done_ev[slot], eng->stream);
    return (int)e;
}

extern "C" int bmb_dv_inception_sync(bmb_dv_engine eng, int slot, float* out_probs) {
    if (!eng || !out_probs || slot < 0 || slot > 1) return (int)cudaErrorInvalidValue;
    cudaError_t e = cudaEventSynchronize(eng->done_ev[slot]);
    if (e != cudaSuccess) return (int)e;
    memcpy(out_probs, eng->h_probs[slot], (size_t)eng->batch_size * 3 * 4);
    return 0;
}
