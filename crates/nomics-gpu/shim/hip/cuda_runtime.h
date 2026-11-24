// HIP stand-in for <cuda_runtime.h> (built with `--features hip`; build.rs puts
// shim/hip/ first on hipcc's include path, so the CUDA sources in shim/*.cu
// compile unchanged for AMD GPUs). Only what those sources use is mapped.
//
// Notes for readers of the CUDA sources:
// - Warp-sync intrinsics: HIP requires a 64-bit lane mask (a 32-bit one is a
//   compile error), so every *_sync call's mask is widened here. Kernels assume
//   32-lane warps; build.rs compiles for wave32 targets only (RDNA, gfx10+) and
//   nomics_device_info_get refuses a device whose warpSize is not 32.
// - SIMD-in-a-word intrinsics (__vadd2 and friends) do not exist in HIP; they
//   are written out below with CUDA's documented semantics.
// - Host memory is NOT dereferenceable in place on these GPUs: every launch
//   maps its host buffers first (host_map.cuh, nm_map).
#pragma once

#include <hip/hip_runtime.h>
// Headers that declare their own *_sync overloads must be seen before the
// mask-widening macros below (hipCUB includes them later otherwise).
#include <hip/hip_bf16.h>
#include <hip/hip_fp16.h>

#ifndef NOMICS_HIP
#define NOMICS_HIP 1  // build.rs also passes -DNOMICS_HIP=1
#endif

#if defined(__HIP_DEVICE_COMPILE__) && defined(__AMDGCN_WAVEFRONT_SIZE) && __AMDGCN_WAVEFRONT_SIZE != 32
#error "nomics kernels need 32-lane warps (RDNA, gfx10+, wave32)"
#endif

// ---- Runtime API ----
typedef hipError_t cudaError_t;
typedef hipStream_t cudaStream_t;
typedef hipEvent_t cudaEvent_t;
typedef hipDeviceProp_t cudaDeviceProp;

#define cudaSuccess hipSuccess
#define cudaErrorInvalidValue hipErrorInvalidValue
#define cudaErrorMemoryAllocation hipErrorOutOfMemory
#define cudaErrorInvalidConfiguration hipErrorInvalidConfiguration
#define cudaStreamNonBlocking hipStreamNonBlocking
#define cudaMemcpyDeviceToHost hipMemcpyDeviceToHost
#define cudaDevAttrMultiProcessorCount hipDeviceAttributeMultiprocessorCount

#define cudaGetLastError hipGetLastError
#define cudaGetErrorString hipGetErrorString
#define cudaGetDevice hipGetDevice
#define cudaGetDeviceProperties hipGetDeviceProperties
#define cudaDeviceGetAttribute hipDeviceGetAttribute
#define cudaDeviceSynchronize hipDeviceSynchronize
#define cudaDeviceGetStreamPriorityRange hipDeviceGetStreamPriorityRange
#define cudaStreamCreateWithPriority hipStreamCreateWithPriority
#define cudaStreamSynchronize hipStreamSynchronize
#define cudaStreamDestroy hipStreamDestroy
#define cudaEventCreate hipEventCreate
#define cudaEventDestroy hipEventDestroy
#define cudaEventRecord hipEventRecord
#define cudaEventSynchronize hipEventSynchronize
#define cudaEventElapsedTime hipEventElapsedTime
#define cudaMallocAsync hipMallocAsync
#define cudaFreeAsync hipFreeAsync
#define cudaMemcpy hipMemcpy
#define cudaOccupancyMaxActiveBlocksPerMultiprocessor hipOccupancyMaxActiveBlocksPerMultiprocessor

// CUDA's template overload taking the symbol itself.
template <class T>
static inline hipError_t cudaGetSymbolAddress(void** p, const T& symbol) {
    return hipGetSymbolAddress(p, HIP_SYMBOL(symbol));
}

// The L1/shared-memory carveout is an NVIDIA tuning hint with no AMD
// equivalent: accepted and ignored.
enum { cudaFuncAttributePreferredSharedMemoryCarveout = 0x7fff0001 };
template <class F>
static inline hipError_t cudaFuncSetAttribute(F, int, int) {
    return hipSuccess;
}

// ---- Warp-sync intrinsics: widen the 32-bit masks the CUDA sources pass ----
#define __shfl_sync(m, ...) __shfl_sync((unsigned long long)(m), __VA_ARGS__)
#define __shfl_up_sync(m, ...) __shfl_up_sync((unsigned long long)(m), __VA_ARGS__)
#define __shfl_down_sync(m, ...) __shfl_down_sync((unsigned long long)(m), __VA_ARGS__)
#define __shfl_xor_sync(m, ...) __shfl_xor_sync((unsigned long long)(m), __VA_ARGS__)
#define __any_sync(m, p) __any_sync((unsigned long long)(m), p)
#define __all_sync(m, p) __all_sync((unsigned long long)(m), p)
#define __ballot_sync(m, p) __ballot_sync((unsigned long long)(m), p)
#define __reduce_max_sync(m, v) __reduce_max_sync((unsigned long long)(m), v)
#define __reduce_min_sync(m, v) __reduce_min_sync((unsigned long long)(m), v)
// A wave executes in lockstep; HIP's masked form also checks the mask.
#define __syncwarp(...) __syncwarp()

// ---- Missing device functions ----

// CUDA's per-kernel register cap: a GB10 occupancy tuning hint. No-op here
// (AMD occupancy is tuned with __launch_bounds__ / amdgpu attributes).
#define __maxnreg__(n)
// Kernel parameters are always read from constant kernel-argument memory on
// AMD; CUDA's annotation only forbids taking a local copy.
#define __grid_constant__

// s_sleep's argument is an immediate in units of 64 clocks (~0.3 us here);
// only used as a back-off in a spin loop.
__device__ static inline void __nanosleep(unsigned) { __builtin_amdgcn_s_sleep(8); }

// SIMD-in-a-word helpers, per CUDA's documentation: two 16-bit halves, each
// computed independently; add/sub wrap (no saturation).
__device__ static inline unsigned nm_lo16(unsigned x) { return x & 0xffffu; }
__device__ static inline unsigned nm_hi16(unsigned x) { return x >> 16; }
__device__ static inline unsigned nm_pack16(unsigned lo, unsigned hi) { return (lo & 0xffffu) | (hi << 16); }
__device__ static inline int nm_s16(unsigned h) { return (int)(short)(unsigned short)h; }

__device__ static inline unsigned __vadd2(unsigned a, unsigned b) {
    return nm_pack16(nm_lo16(a) + nm_lo16(b), nm_hi16(a) + nm_hi16(b));
}
__device__ static inline unsigned __vsub2(unsigned a, unsigned b) {
    return nm_pack16(nm_lo16(a) - nm_lo16(b), nm_hi16(a) - nm_hi16(b));
}
__device__ static inline unsigned __vmaxs2(unsigned a, unsigned b) {
    const int al = nm_s16(nm_lo16(a)), bl = nm_s16(nm_lo16(b));
    const int ah = nm_s16(nm_hi16(a)), bh = nm_s16(nm_hi16(b));
    return nm_pack16((unsigned)(al > bl ? al : bl), (unsigned)(ah > bh ? ah : bh));
}
__device__ static inline unsigned __vmaxu2(unsigned a, unsigned b) {
    const unsigned al = nm_lo16(a), bl = nm_lo16(b), ah = nm_hi16(a), bh = nm_hi16(b);
    return nm_pack16(al > bl ? al : bl, ah > bh ? ah : bh);
}
__device__ static inline unsigned __vminu2(unsigned a, unsigned b) {
    const unsigned al = nm_lo16(a), bl = nm_lo16(b), ah = nm_hi16(a), bh = nm_hi16(b);
    return nm_pack16(al < bl ? al : bl, ah < bh ? ah : bh);
}
// max(a, b, 0) per signed 16-bit half.
__device__ static inline unsigned __vimax_s16x2_relu(unsigned a, unsigned b) {
    int l = nm_s16(nm_lo16(a)), h = nm_s16(nm_hi16(a));
    const int bl = nm_s16(nm_lo16(b)), bh = nm_s16(nm_hi16(b));
    l = l > bl ? l : bl;
    h = h > bh ? h : bh;
    return nm_pack16((unsigned)(l > 0 ? l : 0), (unsigned)(h > 0 ? h : 0));
}
// max(a, b, 0), signed 32-bit.
__device__ static inline int __vimax_s32_relu(int a, int b) {
    const int m = a > b ? a : b;
    return m > 0 ? m : 0;
}

// PTX prmt.b32 in its default mode: byte i of the result is byte (n & 7) of
// {b, a} (a = bytes 0-3), replaced by its sign replicated when n & 8, where n
// is nibble i of sel. Exact for every selector (the wave kernels rely on the
// sign-replicate bit, which __byte_perm masks off).
__device__ static inline unsigned nm_prmt(unsigned a, unsigned b, unsigned sel) {
    const unsigned long long bytes = ((unsigned long long)b << 32) | a;
    unsigned d = 0;
#pragma unroll
    for (int i = 0; i < 4; ++i) {
        const unsigned n = (sel >> (4 * i)) & 0xfu;
        unsigned v = (unsigned)(bytes >> (8 * (n & 7u))) & 0xffu;
        if (n & 8u) v = (v & 0x80u) ? 0xffu : 0u;
        d |= v << (8 * i);
    }
    return d;
}

// Hide a value from the optimizer (CUDA sources use an empty PTX mov).
__device__ static inline unsigned nm_opaque(unsigned x) {
    asm volatile("" : "+v"(x));
    return x;
}
