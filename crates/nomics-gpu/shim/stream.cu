// Streams and tickets: the asynchronous launch ABI (nomics_gpu.h).
#include "ticket.cuh"

#include <new>

extern "C" int nomics_stream_create(int priority, nomics_stream* out) {
    if (out == nullptr) return cudaErrorInvalidValue;
    *out = nullptr;
    int least = 0, greatest = 0;
    cudaError_t e = cudaDeviceGetStreamPriorityRange(&least, &greatest);
    if (e != cudaSuccess) return e;
    cudaStream_t stream = nullptr;
    // Nonblocking: no implicit synchronization with the legacy default stream.
    e = cudaStreamCreateWithPriority(&stream, cudaStreamNonBlocking, priority ? greatest : least);
    if (e != cudaSuccess) return e;
    *out = (nomics_stream)stream;
    return cudaSuccess;
}

__global__ void nomics_warm_kernel() {}

extern "C" int nomics_stream_warm(nomics_stream stream) {
    if (stream == nullptr) return cudaErrorInvalidValue;
    cudaStream_t s = (cudaStream_t)stream;
    nomics_warm_kernel<<<1, 1, 0, s>>>();
    cudaError_t e = cudaGetLastError();
    const cudaError_t synced = cudaStreamSynchronize(s);
    return e != cudaSuccess ? e : synced;
}

extern "C" int nomics_stream_destroy(nomics_stream stream) {
    if (stream == nullptr) return cudaSuccess;
    cudaStream_t s = (cudaStream_t)stream;
    const cudaError_t synced = cudaStreamSynchronize(s);
    const cudaError_t destroyed = cudaStreamDestroy(s);
    return synced != cudaSuccess ? synced : destroyed;
}

cudaError_t ticket_begin(cudaStream_t stream, nomics_ticket_s** out) {
    *out = nullptr;
    nomics_ticket_s* t = new (std::nothrow) nomics_ticket_s{stream, nullptr, nullptr};
    if (t == nullptr) return cudaErrorMemoryAllocation;
    cudaError_t e = cudaEventCreate(&t->t0);
    if (e == cudaSuccess) e = cudaEventCreate(&t->t1);
    if (e == cudaSuccess) e = cudaEventRecord(t->t0, stream);
    if (e != cudaSuccess) {
        // Nothing of this launch is enqueued (recording t0 failed or never ran).
        if (t->t0) cudaEventDestroy(t->t0);
        if (t->t1) cudaEventDestroy(t->t1);
        delete t;
        return e;
    }
    *out = t;
    return cudaSuccess;
}

static void ticket_free(nomics_ticket_s* t) {
    cudaEventDestroy(t->t0);
    cudaEventDestroy(t->t1);
    delete t;
}

cudaError_t ticket_finish(nomics_ticket_s* t, cudaError_t pending, nomics_ticket* out) {
    *out = nullptr;
    cudaError_t e = pending;
    if (e == cudaSuccess) e = cudaEventRecord(t->t1, t->stream);
    if (e != cudaSuccess) {
        // Earlier enqueues of this launch may be running: finish them before
        // the caller reuses or frees the buffers they touch.
        cudaStreamSynchronize(t->stream);
        ticket_free(t);
        return e;
    }
    *out = (nomics_ticket)t;
    return cudaSuccess;
}

extern "C" int nomics_ticket_wait(nomics_ticket ticket, float* out_ms) {
    if (out_ms) *out_ms = 0.0f;
    if (ticket == nullptr) return cudaSuccess;  // nothing was launched
    nomics_ticket_s* t = (nomics_ticket_s*)ticket;
    // t1 follows every enqueue of the launch on its stream. Waiting on the
    // event, not the stream, leaves later launches on the stream running.
    cudaError_t e = cudaEventSynchronize(t->t1);
    float ms = 0.0f;
    if (e == cudaSuccess) e = cudaEventElapsedTime(&ms, t->t0, t->t1);
    // On failure, drain the stream before the caller touches the buffers.
    if (e != cudaSuccess) cudaStreamSynchronize(t->stream);
    if (e == cudaSuccess && out_ms) *out_ms = ms;
    ticket_free(t);
    return e;
}

#ifndef NOMICS_HIP
// CUDA dereferences host memory in place: registration is a no-op.
extern "C" int nomics_host_register(const void*, size_t) { return cudaSuccess; }
extern "C" int nomics_host_unregister(const void*) { return cudaSuccess; }
#else
// HIP: host memory is mapped into the GPU's page tables before use
// (host_map.cuh). A registered range is mapped once and skipped by nm_map
// until it is unregistered, which the caller does before freeing it.
#include "host_map.cuh"

#include <mutex>
#include <unistd.h>
#include <vector>

namespace {
struct nm_range {
    uintptr_t start, end;
};
std::mutex nm_ranges_lock;
std::vector<nm_range> nm_ranges;  // guarded by nm_ranges_lock

hipError_t nm_advise(uintptr_t at, size_t n) {
    const uintptr_t page = (uintptr_t)sysconf(_SC_PAGESIZE);
    const uintptr_t start = at & ~(page - 1);
    const uintptr_t end = (at + n + page - 1) & ~(page - 1);
    return hipMemAdvise((void*)start, end - start, hipMemAdviseSetAccessedBy, 0);
}
}  // namespace

cudaError_t nm_map(const void* p, size_t n) {
    if (p == nullptr || n == 0) return cudaSuccess;
    const uintptr_t at = (uintptr_t)p;
    {
        std::lock_guard<std::mutex> lock(nm_ranges_lock);
        for (const nm_range& r : nm_ranges)
            if (at >= r.start && at + n <= r.end) return cudaSuccess;
    }
    return nm_advise(at, n);
}

extern "C" int nomics_host_register(const void* ptr, size_t len) {
    if (ptr == nullptr || len == 0) return hipErrorInvalidValue;
    const hipError_t e = nm_advise((uintptr_t)ptr, len);
    if (e != hipSuccess) return e;
    std::lock_guard<std::mutex> lock(nm_ranges_lock);
    nm_ranges.push_back({(uintptr_t)ptr, (uintptr_t)ptr + len});
    return hipSuccess;
}

extern "C" int nomics_host_unregister(const void* ptr) {
    // The GPU mapping itself goes away when the memory is unmapped.
    std::lock_guard<std::mutex> lock(nm_ranges_lock);
    for (size_t i = 0; i < nm_ranges.size(); ++i) {
        if (nm_ranges[i].start == (uintptr_t)ptr) {
            nm_ranges.erase(nm_ranges.begin() + (ptrdiff_t)i);
            return hipSuccess;
        }
    }
    return hipErrorInvalidValue;
}
#endif
