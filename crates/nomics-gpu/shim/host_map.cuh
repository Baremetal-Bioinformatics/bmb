// Making host buffers visible to the GPU before a launch reads them.
//
// CUDA on the GB10 dereferences ordinary host memory in place, so this is a
// no-op there. AMD GPUs without XNACK (the Radeon 890M, gfx1150) fault on any
// host page not mapped into the GPU's page tables beforehand, and a fault
// aborts the process (no error return, so no CPU fallback). Under HIP every
// entry point therefore maps each host buffer it touches, whole pages, with
// hipMemAdvise(SetAccessedBy): no copy, and kernels read it at full memory
// bandwidth. A mapping dies with the memory (munmap), and a later allocation
// at the same address is not mapped, so nothing is cached by address: launches
// map every time (~1.6 ms per GiB, much less for ranges already mapped), except
// inside ranges held by nomics_host_register, which stay valid until
// unregistered.
#pragma once
#include <cuda_runtime.h>
#include <stddef.h>

#ifdef NOMICS_HIP
#define NM_MAPS_HOST 1
// Map [p, p + n) (rounded out to whole pages). Defined in stream.cu.
cudaError_t nm_map(const void* p, size_t n);
#else
#define NM_MAPS_HOST 0
static inline cudaError_t nm_map(const void*, size_t) { return cudaSuccess; }
#endif

// Kernels this backend does not implement (yet): callers keep the CPU path.
// The Rust side maps this status to GpuError::Unavailable under `hip`, as it
// does for the Metal shim's NM_UNSUPPORTED (same value).
#define NM_UNSUPPORTED 1000
