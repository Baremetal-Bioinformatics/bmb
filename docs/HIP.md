# HIP backend (AMD GPUs, ROCm): experimental

`--features hip` builds nomics' existing CUDA kernels for AMD GPUs with hipcc.
It was first tested on 2026-11-19 on a Radeon 890M iGPU: Ryzen AI 9 HX PRO 370,
gfx1150, ROCm 7.2.4. The test box was an Ubuntu 24.04 LXC container on a Linux host,
using the host kernel's amdgpu driver.

## Build

```sh
cargo build --release -p nomics --features hip    # implies `cuda`
# NOMICS_HIPCC (default /opt/rocm/bin/hipcc), NOMICS_HIP_ARCH (default gfx1150)
```

ROCm needs these packages:
`rocm-hip-runtime-dev hipcub-dev rocminfo rocm-smi-lib`.
`/opt/rocm/lib` must be on the loader path
(`echo /opt/rocm/lib > /etc/ld.so.conf.d/rocm.conf && ldconfig`).

Only wave32 targets (RDNA, gfx10+) are accepted, because the kernels assume
32-lane warps. CDNA/Instinct (wave64) would need the warp code reworked.

## How it works

- **One kernel source.** `shim/*.cu` compiles unchanged. hipcc sees `shim/hip/`
  first on its include path, where stand-in `<cuda_runtime.h>` and
  `<cub/cub.cuh>` headers do the following:
  - map the runtime API;
  - widen warp-sync masks to 64 bits (HIP rejects 32-bit masks);
  - write out CUDA's SIMD-in-a-word intrinsics (`__vadd2`, `__vimax_s16x2_relu`, …);
  - emulate PTX `prmt` exactly, including the sign-replicate selector bit the
    wave kernels rely on;
  - make `__maxnreg__` / `__grid_constant__` / the shared-memory carveout no-ops.
- **Inline PTX.** The wave kernels' inline PTX (`prmt`, `ld.shared`/`st.shared`,
  the opaque `mov`) has `#ifdef NOMICS_HIP` alternatives in `ksw.cu`, using LDS
  address-space pointers.
- **`-ffp-contract=off`** matches nvcc's `--fmad=false`.
- **`hip` implies `cuda`**, so every Rust path is shared. The Rust side only calls
  the C ABI. `GpuError::Cuda` carries `hipError_t` values and prints as "HIP error".
  The shim's `NM_UNSUPPORTED` (1000) maps to `GpuError::Unavailable`.

### Host memory: mapped per launch

The 890M reports `pageableMemoryAccess=0` and has no XNACK. A kernel that reads
an ordinary host pointer takes a GPU page fault, and that **aborts the
process**: no error code comes back, so there is no CPU fallback. `HSA_XNACK=1`
does not help. One `hipMemAdvise(SetAccessedBy)` (or `hipHostRegister`) on the
range fixes it. After that the GPU reads host memory in place at full speed:

| 1 GiB `hipcub` sum | Result |
|---|---|
| Plain pageable pointer | GPU page fault |
| Same buffer after `hipMemAdvise(SetAccessedBy)` | 80.6 GB/s, 2 ms setup |
| Same buffer after `hipHostRegister` | 81.6 GB/s, 2 ms setup |
| `hipMalloc` + copy | 81.8 GB/s, plus a 90 ms copy |

On the GB10, host-registering measured 15× slower. Here it is free. So every
entry point maps the host buffers it touches (`shim/host_map.cuh`, `nm_map`), in
whole pages, using the same extents the Metal shim binds. These edge cases were
tested:

| Case | Result |
|---|---|
| GPU writes to a mapped host buffer | work |
| Unaligned heap pointers sharing pages | work |
| Repeated and overlapping advise calls | work |
| Buffers not mlocked and never touched before mapping | work |
| **Memory freed and then reallocated at the same address** | **not mapped**: GPU page fault |

Because of that last case, `nm_map` never caches by address and maps on every
launch. Ranges held by `nomics_host_register` (`GpuHostBuf`) are mapped once
and skipped until they are unregistered, which happens before they are freed.
Everything mapped at once must fit in the GTT aperture: 46 GiB on the test box,
reported as `max_buffer_bytes`.

### Defaults under `hip`

| Stage | Where | Override |
|---|---|---|
| Seeding | **CPU** (`verify --device cuda` does not set `NOMICS_GPU_SEED`) | `NOMICS_GPU_SEED=1` |
| Fused extend | GPU | `NOMICS_GPU_EXTEND=0` |
| Mate rescue | **GPU, even with CPU seeding** (on CUDA it only runs with GPU seeding) | `NOMICS_GPU_RESCUE=0`; `=1` forces it on any GPU build |
| PairHMM (HaplotypeCaller) | **CPU**: exact on the GPU but slower | `NOMICS_GPU=1` |

The striped `ksw_align2` kernel is not ported. It returns Unavailable and the
wavefront kernel is used instead, as on Metal.

## Results (Radeon 890M, 20 of 24 threads)

### Uninstrumented alternating `tier1` A/B (`1fb177f`, 2026-11-25)

Six uninstrumented alternating launches (`cpu, hip, hip, cpu, cpu, hip`, 20
threads, `--spill-prep`, dense SA interval 4, no `NOMICS_TIMING=1`) ran back to
back on the idle Radeon 890M container (`91 GiB` physical RAM probed by
`nomics doctor`, `66.89 GiB/s` 256 MiB GPU sum; `quick-synthetic-v1` `41/41` in
`0.42 s`, `0.004 Wh`). All six runs passed `41/41` against
`reference/tier1-wes-20261008-r1.digest.tsv` (`42,358` VCF records each):

| Backend | Wall (s) | Median wall (s) | Align (s) | Median align (s) | Peak RSS (GB) | Digests |
|---|---|---:|---|---:|---:|---|
| CPU-only build | 1,555.76, 1,451.54, 1,476.84 | **1,476.84** | 1,338.41, 1,251.77, 1,279.31 | **1,279.31** | 21.31–21.39 | **41/41 PASS (3/3)** |
| HIP defaults (CPU seed + GPU extend & rescue) | 1,369.12, 1,427.47, 1,353.44 | **1,369.12** | 1,159.38, 1,213.16, 1,142.65 | **1,159.38** | 22.76–23.00 | **41/41 PASS (3/3)** |

At the medians on `1fb177f`, HIP defaults run **1.08× faster end to end**
(`1,476.84 → 1,369.12 s`) and **1.10× faster in alignment** (`1,279.31 → 1,159.38 s`).
Every HIP run (`1,353–1,427 s`) beat every CPU run (`1,452–1,556 s`). With
three runs per arm that is the least evidence that can separate two arms (1
ordering in 20 by chance), and the slowest HIP run beat the fastest CPU run by
24 s. Across all nine CPU/HIP pairings the ratio is 1.02–1.15×. Read 1.08× as a
small measured advantage on this host, not a settled figure.

These timings supersede the single runs below, and the two sets are not
comparable run for run. Against 2026-11-19 the CPU-only build is faster
(`1,944 → 1,452–1,556 s`), the HIP defaults are slower
(`1,274 → 1,353–1,427 s`), and peak RSS is about 10 GB lower on both arms.
Those differences have not been attributed to a code, configuration or
host-load change, so the earlier single-run gap (1,944 s against 1,274 s) is
not a margin that later narrowed. The A/B compared the CPU-only build with the
HIP defaults only; it did not run GPU seeding or extend without rescue.

### First runs (2026-11-19, single runs, 52 GB memory cap)

| Run | Wall | Peak RSS | Digests |
|---|---|---|---|
| tier0, `NOMICS_DIAG=1 NOMICS_GPU_SEED=1` | 45 s | 15.4 GB | **41/41 PASS** |
| tier1 exome, `--spill-prep`, CPU-only build | 1,944 s | 32.3 GB | 41/41 PASS |
| tier1, `--spill-prep`, `NOMICS_DIAG=1 NOMICS_GPU_SEED=1` (GPU seed + extend + rescue) | 1,795 s | 33.1 GB | **41/41 PASS** |
| tier1, `--spill-prep`, CPU seeding, GPU fused extend only | 1,436 s | 32.9 GB | **41/41 PASS** |
| tier1, `--spill-prep`, CPU seeding, GPU extend + rescue (the HIP defaults) | 1,274 s | 32.9 GB | **41/41 PASS** |

**Timing caveat.** Each tier1 row is a single run on a laptop iGPU, and the
machine was not confirmed idle during the runs. The digests are firm; the wall
times are indicative only and are superseded by the A/B above. The gap between
extend only and extend + rescue is within what one run per configuration can
resolve, and it has not been repeated. The GPU seeding row also ran with
`NOMICS_DIAG=1` (guard pages and canaries), so its time is not comparable with
the others.

In these tier1 GPU runs, all 507 M fused-extend jobs ran on the GPU with 0 CPU
fallbacks and 0 band retries. Tests that pass:

- `nomics-gpu` unit tests, `nomics selftest`, and `ksw_align2_gpu` (GPU vs CPU
  at every kernel width).
- The CUDA build of the same branch still builds and passes the `nomics-gpu`
  and `ksw_align2_gpu` tests on the Spark.

**Don't use GPU seeding on this class of GPU.** The seed kernel took ~13 s per
662k-read batch, against ~1.5 s on the GB10, and ~1,590 s of GPU time over
tier1. Random 16-byte loads run at ~550 M/s (~9 GB/s) on the 890M whatever the
memory (host-mapped, `hipHostMalloc` or `hipMalloc`), against 81 GB/s
streaming. The BWT walk is all random loads.

## Profile (rocprofv3 kernel trace, tier0 with GPU rescue)

**The run is CPU-bound, not GPU-bound.**

- tier0 used 3.9 s of GPU kernel time in a 52 s run. That scales to roughly a
  quarter of the time GPU-busy on tier1, which ran at 1,600–1,676% CPU on 20
  threads.
- `fused_bin_kernel<32,5>` is 48% of GPU time, `<16,5>` 18%, `<32,4>` 10%, and
  the rescue `ksw_wave_pair_kernel<5>` 9%.
- `-Rpass-analysis=kernel-resource-usage`:
  - **Fused kernels:** no spills, 8–16 waves/SIMD.
  - **Wide rescue variants** (`ksw_wave(_pair)_kernel<6,8,16>`) are held to 128
    VGPRs and spill 32–252 B/lane. Those widths only serve reads over ~160 bp,
    so 151 bp exomes use `<5>`, which doesn't spill.

So kernel tuning has little to gain on this box. Moving CPU work to the GPU is
the likelier lever. The single runs suggest GPU rescue did that (1,436 s with
extend only against 1,274 s with rescue), but that gap has not been repeated.

## PairHMM

Ported (buffer mapping only; the recurrence is explicit `__dadd_rn`/`__dmul_rn`).
`pairhmm_bench` on a tier0 HaplotypeCaller dump (109,827 pairs, 0.83 G cells):

| | Throughput |
|---|---|
| GPU (890M) kernel | 1.71 G cells/s, **0 bit mismatches** |
| CPU portable lanes, 20 threads | 3.07 G cells/s |
| CPU prefix trie, 20 threads | 6.76 G pair-cells/s |

FP64 on consumer RDNA is too slow to help, so the GPU path is opt-in
(`NOMICS_GPU=1`). tier0 with it still passes 41/41, but HaplotypeCaller took
9.6 s against 7.0 s without it.

## Next

- Move more CPU work to the GPU. The GPU is mostly idle here, so the CPU stages
  of alignment, chaining and pairing, are where time goes.
- Wave64 (CDNA) support would need the warp code reworked. A discrete RDNA card
  should work as is, and may well make GPU seeding pay.
