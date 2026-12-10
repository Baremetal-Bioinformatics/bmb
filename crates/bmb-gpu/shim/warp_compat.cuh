// Portable warp reduction fallbacks for pre-Ampere CUDA architectures (e.g. Turing sm_75).
// On sm_80+ (Ampere, Ada, Hopper, Blackwell) and HIP, hardware __reduce_{min,max}_sync is used directly.
#pragma once

#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ < 800 && !defined(BMB_HIP)

__device__ __forceinline__ unsigned bmb_compat_reduce_max_sync(unsigned mask, unsigned v) {
    if (mask == 0xffffffffu) {
        for (int off = 16; off > 0; off >>= 1) {
            unsigned o = __shfl_xor_sync(mask, v, off);
            if (o > v) v = o;
        }
        return v;
    }
    unsigned m = mask;
    unsigned acc = v;
    while (m) {
        int src = __ffs((int)m) - 1;
        m &= m - 1u;
        unsigned o = __shfl_sync(mask, v, src);
        if (o > acc) acc = o;
    }
    return acc;
}

__device__ __forceinline__ int bmb_compat_reduce_max_sync(unsigned mask, int v) {
    if (mask == 0xffffffffu) {
        for (int off = 16; off > 0; off >>= 1) {
            int o = __shfl_xor_sync(mask, v, off);
            if (o > v) v = o;
        }
        return v;
    }
    unsigned m = mask;
    int acc = v;
    while (m) {
        int src = __ffs((int)m) - 1;
        m &= m - 1u;
        int o = __shfl_sync(mask, v, src);
        if (o > acc) acc = o;
    }
    return acc;
}

__device__ __forceinline__ unsigned bmb_compat_reduce_min_sync(unsigned mask, unsigned v) {
    if (mask == 0xffffffffu) {
        for (int off = 16; off > 0; off >>= 1) {
            unsigned o = __shfl_xor_sync(mask, v, off);
            if (o < v) v = o;
        }
        return v;
    }
    unsigned m = mask;
    unsigned acc = v;
    while (m) {
        int src = __ffs((int)m) - 1;
        m &= m - 1u;
        unsigned o = __shfl_sync(mask, v, src);
        if (o < acc) acc = o;
    }
    return acc;
}

__device__ __forceinline__ int bmb_compat_reduce_min_sync(unsigned mask, int v) {
    if (mask == 0xffffffffu) {
        for (int off = 16; off > 0; off >>= 1) {
            int o = __shfl_xor_sync(mask, v, off);
            if (o < v) v = o;
        }
        return v;
    }
    unsigned m = mask;
    int acc = v;
    while (m) {
        int src = __ffs((int)m) - 1;
        m &= m - 1u;
        int o = __shfl_sync(mask, v, src);
        if (o < acc) acc = o;
    }
    return acc;
}

#define __reduce_max_sync(mask, val) bmb_compat_reduce_max_sync((mask), (val))
#define __reduce_min_sync(mask, val) bmb_compat_reduce_min_sync((mask), (val))

#endif
