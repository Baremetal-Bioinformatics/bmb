# Apple Silicon / Metal: `nomics run` on an M4 Max (2026-10-25/26)

24 h on an EC2 `mac-m4max.metal` (Apple M4 Max, 16 cores, 40-core GPU, 128 GiB,
macOS **15.8**), branch `metal/phase-b`. Plan, log and caveats:
`docs/strategy/metal-sprint.md`. Every run below is gated against the sarek 3.10.0
reference run by `nomics dev digest` and the committed manifests: 41 normalized artifact
digests (24 chunk FASTQs, 12 chunk BAMs, md.bam, metrics, recal table, recal.bam, VCF).
No run failed a gate.

## What runs on the GPU (Metal, `--features metal`)

| Kernel | Port of | Exactness evidence |
|---|---|---|
| seed search (`mem_collect_intv`, two-pass 64/128 lists) | `seed.cu` | `seed_gate`: all 991,118 tier0 reads identical to the CPU (cap64, two-pass, k = 12 table, plain lists) |
| mate rescue (`ksw_align2` wavefront) | `ksw.cu` | `ksw_bench`: 0 / 62,000 (exome) and 0 / 70,248 (wgs20) mismatches; synthetic windows up to 4 kb and reads up to 512 bp, all five kernel widths |
| fused seed extension (left + right `ksw_extend2`, band retries) | `fused.cu` + `extend_v3.cuh` | `fused_bench`: 0 mismatches on the tier0 dump (200,888 jobs), the band-retry fixture and the 30× dump (5,434,925 jobs, 7.84 M calls) |
| PairHMM | — | stays on the CPU: FP64, and Metal has no double |

Host memory is read in place (`newBufferWithBytesNoCopy`). Long-lived buffers (the
3.2 GB BWT, seed and engine buffers) are registered once (`nomics_gpu::GpuHostBuf`). The
kit carries the kernels prebuilt (minimum macOS 15.0), because EC2's macOS images have no
Metal compiler.

## Tier1 exome (HG002 WES, 40.9 M pairs), FASTQ → VCF, 16 threads

| Configuration | total | prep | align | markdup | BQSR | HC | peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|
| CPU arm | 693.2–706.6 s | 19.5–36.2 | 582 | 33 | 20.4 | 21 | 110 GB |
| Metal seeds + rescue | 379.2–380.6 s | 19.7 | 285 | 33 | 20.3 | 21 | 111–115 GB |
| + BWT registered, two-pass seeding | 372.0 s | 19.8 | 277 | 33 | 20.1 | 23 | 115 GB |
| **+ fused extension, 6 GPU lanes (final)** | **320.0 / 333.0 s** | 29 / 43 | **216 / 215** | 33 | 20.3 | 21 | 125 GB |

The final configuration is **2.1–2.2× the CPU arm (align 2.7×)**. Totals vary in prep,
because at 122–127 GB peak the FASTQs fall out of the page cache. There is no swapping.

GPU extension lanes (tiles in flight; fused, two-pass, align in s): 2: 314.4, 4: 250.1,
5: 239.2, 6: 237.8 / 240.0, 7: 245.1, 8: 260.7. Metal has no queue priorities, so with
2 lanes extension tiles queue behind seeding and fused extension costs more than it saves.
The Metal default is 6.

## 30× whole genome (HG002 SRR14724532, 350 M pairs), FASTQ → VCF, 16 threads

Whole-genome mode turns on by itself. The x86 golden's scatter order and `@RG DS` are used,
and the gate is `reference/wgs30-x86-r1.digest.tsv`.

| Configuration (dense SA interval 4) | total | prep | align | markdup | BQSR | HC | peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|
| CPU arm | 10,421 s (2 h 54 m) | 487 | 8,903 | 283 | 212 | 1,010 | 90 GB |
| **Metal, fused extension** | **4,973 s (1 h 23 m)** | 502 | 3,465 | 284 | 214 | 997 | 105 GB |
| Metal, same, `NOMICS_TIMING=1` | 5,592 s | 444 | 4,072 | 284 | 215 | 1,009 | 105 GB |

**Metal is 2.10× the CPU arm end to end (align 2.57×).** `NOMICS_TIMING=1` itself costs
~15% of alignment at 30×, because its per-lookup counters contend across 16 threads, so
profiles taken with it overstate CPU time.

| Metal, fused, **dense SA interval 2** (15 GB; cache build ~1 min included) | 5,015 s | 502 | 3,444 | 284 | 216 | 997 | 108 GB |

**Dense SA interval 2 does not shorten the Metal run** (align 3,444 vs 3,465 s), although
it cuts chaining CPU (32% → 11.5% of samples). The Metal arm at 30× is therefore **not
CPU-bound**: `sample` shows ~57% of thread time outside wait states. The timing log's
"align busy" counts lanes waiting on GPU tiles as busy, so do not read it as CPU use.
The limit is GPU throughput or how the batch pipeline overlaps CPU and GPU work.

**The GPU is saturated:** `powermetrics` during a 30× Metal run shows GPU HW active
residency 94–100% at its top clock (1,578 MHz), while a P-core cluster is 76–99% active.
Summed kernel time agrees. Mate rescue is 799 M calls and 1,936 s, seeding 1,300 s, fused
extension ~1,000–1,400 s, against a ~4,000 s timeline.

Matched configuration, dense SA interval 2 (every run 41/41):

| HG002 30×, dense SA 2 | total | prep | align | markdup | BQSR | HC | peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|
| CPU arm | 10,161 s (2 h 49 m) | 489 | 8,647 | 283 | 213 | 998 | 96 GB |
| Metal, fused, 6 GPU lanes | 5,015 s | 502 | 3,444 | 284 | 216 | 997 | 108 GB |
| **Metal, fused, 6 GPU + 2 CPU extension lanes** (`NOMICS_GPU_EXTEND_CPU_LANES=2`) | **4,707 s (1 h 18 m)** | 502 | **3,191** | 283 | 216 | 997 | 108 GB |
| Metal, fused, 6 GPU lanes, a quarter of mate rescue on the CPU (`NOMICS_GPU_RESCUE_SHARE=0.75`) | 4,707 s | 500 | 3,190 | 283 | 216 | 997 | 108 GB |
| **Metal, fused, 6 GPU + 2 CPU lanes and rescue share 0.75 (best)** | **4,592 s (1 h 17 m)** | 388 | **3,080** | 283 | 215 | 997 | 99 GB |

**At matched configuration, Metal is 2.21× the CPU arm end to end (align 2.81×)** with
both levers: `NOMICS_GPU_EXTEND=fused NOMICS_GPU_EXTEND_CPU_LANES=2
NOMICS_GPU_RESCUE_SHARE=0.75` (4,592 vs 10,161 s). With
the GPU saturated, CPU lanes that steal extension tiles add throughput at 30×, while on the
GPU-light exome they did not. `NOMICS_GPU_RESCUE_SHARE` (`16dc7c7`) moves a fraction of mate
rescue back to idle cores. A quarter of rescue on the CPU gives the same −7% align as the
CPU extension lanes: both relieve the saturated GPU, and together they give another −3.5%.

## Where the CPU goes at 30× (Metal arm, `sample`, interval 2)

Share of non-waiting CPU samples during alignment: `chain2aln` / region patching 18%;
BAM and chunk deflate 12%; chaining 11.5% (32% on tier1 at interval 4); allocator /
memmove 9%; reference fetch 8%; `global2` (final CIGAR) 6%; pairing / rescue / MAPQ 6%.
The deflate is mostly `write_chunk`'s zlib-exact chunk FASTQs, which exist only for the
chunk gates (`--write-intermediates`), so production runs skip it.

## Comparison points (other hardware and OS; not a speedup claim)

- Spark (GB10, 20 Arm cores, Linux): tier1 298 s and 30× 4,003 s with fused extension.
- sarek on the Spark: 30× 41,044 s.

## Recommended Metal invocation

`nomics run` built with `--features metal`, plus `NOMICS_GPU_SEED=1 NOMICS_GPU_EXTEND=fused`.
For whole genomes, also `NOMICS_GPU_EXTEND_CPU_LANES=2 NOMICS_GPU_RESCUE_SHARE=0.75`
(30×: 4,592 s, 41/41). Exomes keep the defaults: on the exome the GPU is not saturated, and
the in-memory run peaks at ~125 GB on a 128 GB machine. Defaults stay conservative; the
whole-genome knobs were measured on one machine and one sample.

## Next levers (not started)

- The GPU is the 30× bound. Mate rescue is its largest consumer (799 M calls), so a faster
  rescue kernel (e.g. two problems per simdgroup) or an adaptive rescue share would pay
  first.
- `global2` (final CIGARs, 6% of 30× CPU) on the GPU needs a two-phase output path
  (`reg2aln` → `gen_cigar2` runs per read at emission). Not worth it while the GPU is the
  bound.
- Exome memory: whole-genome (spill) mode would let the exome use dense SA 2 and drop the
  ~125 GB peak. Not measured.

## M5 Ultra (Mac Studio, 512 GB, macOS 27.2), 30× whole genome, 36 threads

12 Super + 24 Performance cores, 80-core GPU (Apple10). Commit `f133eba`, dense SA interval 2,
persistent dense-SA and known-sites caches, inputs in the page cache, `--write-intermediates`.
Every run 41/41 against `reference/wgs30-x86-r1.digest.tsv` with zero GPU failures. Wall energy
is from a metered PDU outlet (about one reading a minute, ±5%). Full log, profile and the
rejected screens: `docs/strategy/m5-ultra-sprint.md`.

| Configuration | runs (s) | median | prep | align | markdup | BQSR | HC | peak RSS | wall Wh |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `apple-metal-workstation` knobs (CPU lanes 2, rescue share 0.75) | 2,004, 1,991 | ~2,000 | 195 | 1,343 | 174 | 70 | 402 | 114 GB | |
| rescue share 1.0, CPU lanes 0 | 9 clean runs, 1,848–1,857 | 1,853 | 190 | 1,203 | 174 | 70 | 402 | 115 GB | 118–129 |
| **`apple-metal-ultra`** (rescue share 1.0, CPU lanes 2, follow 3 chunks) | **1,732, 1,720, 1,712** | **1,720** | 247–256 | 1,064–1,086 | 174 | 70 | 401 | 168–173 GB | 122–129 |

The last two rows ran as three interleaved triplets with a follow-3-only arm (1,759 s median):
the ultra profile was faster in every triplet, by 6.5–7.6% against the second row. Prep times
overlap align (align follows prep's chunks). The CPU arm on the same machine took 4,464 s
(Metal 2.23× end to end).

On this machine the GPU bounds alignment (94% busy in a Metal trace at steady state; 2,008 s
of kernel time inside 1,203 s of align), the reverse of the M4 Max, so all mate rescue goes to
the GPU. Following three prep chunks instead of one removes ~190 s of GPU starvation at the
start of align, at ~+55 GB peak RSS. Comparison: M4 Max 4,592 s (2.7×), Spark 4,003 s (2.3×,
172–176 Wh at the wall).

### `main` @ `8424b87`: sealed release timing (2026-12-04)

Main now carries the code stack measured in the 2026-12-03 release check: the markdup lanes,
the parallel BQSR scan and HaplotypeCaller overlap. It also has the later failure-path fixes,
which cost nothing measurable. Three wgs30 runs used `apple-metal-ultra` settings
(`NOMICS_GPU_SEED=1 NOMICS_GPU_EXTEND=fused NOMICS_GPU_EXTEND_LANES=6
NOMICS_GPU_EXTEND_CPU_LANES=2 NOMICS_GPU_RESCUE_SHARE=1.0 NOMICS_FOLLOW_CHUNKS=3`, SA interval
2) with the same inputs, caches and flags as the table above. They ran back to back on an
otherwise idle machine. Each run passed 41/41 against `reference/wgs30-x86-r1.digest.tsv`,
with Metal warm-up and zero GPU fallbacks. Wall times are `stages.tsv` TOTAL. Peak RSS is
from `/usr/bin/time -l` (nomics' own counter reads 157.6–158.0 GB). Wall Wh is from the same
PDU outlet: Home Assistant readings about every 67 s, trapezoid-integrated over each run
(`bench/m5-ultra-wall-20261204`). SoC Wh is `powermetrics` CPU + GPU + ANE at 1 s. It is
telemetry, not a wall measurement.

| Configuration | runs (s) | median | prep | align | markdup | BQSR | HC | peak RSS | wall Wh | SoC Wh |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`apple-metal-ultra` at `8424b87`** | **1,635.0, 1,595.0, 1,607.2** | **1,607.2** | 250.7 | 1,074.5 | 137.2 | 62.9 | 331.5 | 169.2–169.6 GB | 128.2, 127.9, 131.6 | 79.0–79.1 |

Stage columns are medians. Per run: prep 263.3 / 249.7 / 250.7, align 1,101.0 / 1,059.8 /
1,074.5, markdup 137.2 / 138.4 / 137.0, BQSR 63.0 / 62.9 / 62.8, HC 331.5 / 331.5 / 330.7.
The median is **−112.8 s (−6.6%) against the 1,720 s profile row above**, the same as the
release-check stack (1,607.0, 1,607.2, 1,618.7 s). Markdup (−37 s), BQSR (−7 s) and HC
(−70 s) account for the gain. Prep and align are unchanged within noise. Energy per genome
is the same within the meter's ±5% (129.2 Wh mean against 122–129 Wh). The shorter run
draws more average power (≈290 W).

A fourth back-to-back run produced the sealed record
`community/evidence/2026-12-04-apple-m5-ultra-512g-metal-wgs30-wall.json` through
`nomics bench --tier manifest`. It ran the same build, profile and identity flags and took
1,602.9 s: prep 252.6, align 1,065.5, markdup 138.1, BQSR 65.4, HC 331.3. It passed 41/41
with 4,773,797 VCF records, Metal warm-up and zero GPU fallbacks. Peak RSS was 159.1 GB by
the nomics counter and 170.8 GB by `/usr/bin/time`. Bench passes no known-sites cache, so
this run parsed the three VCFs (32.5 s), but markdup hid the parse. A wall reading has to
be supplied before a run starts, so the record carries the mean of the three harness runs
(129.2 Wh, labelled as a batch mean). Its own window integrates to 130.5 Wh. Its
`powermetrics` telemetry reads 82.9 Wh (`soc-telemetry`).

**CPU arm at `8424b87`.** One wgs30 run of the same commit built without `--features metal`
(`studio_germline_v3.sh wgs30 cpu`, 36 threads, same inputs and caches), right after the runs
above: 4,288.1 s, 41/41, zero fallbacks. Stages: prep 318.1, align 3,753.2, markdup 138.7,
BQSR 63.4, HC 330.2; peak RSS 143.3 GB (`/usr/bin/time`). Wall energy 223.4 Wh (same outlet and
method, `bench/m5-ultra-wall-20261204`). **Metal is 2.67× the CPU arm end to end** (1,607.2 s
median against one 4,288 s run), almost all of it in align (3.49×; prep 1.27×), and takes 42% less wall energy per
genome (129.2 against 223.4 Wh). The earlier 2.23× was measured at `f133eba` against a 4,464 s CPU run.

The same build's other sealed records are `-doctor`, `-quick` and `-tier0` in
`community/evidence/2026-12-04-apple-m5-ultra-512g-metal-*`:
- Quick: 41/41 in 0.16 s. `powermetrics` collected no sample in a run that short, so the
  record has no energy.
- tier0: 41/41 and 1,047 VCF records in 35.3 s, with SoC telemetry 0.139 Wh. Most of that
  time (28.6 s, inside BQSR) is the uncached known-sites parse, which a short exome cannot
  hide. tier0 on this record measures setup cost, not throughput.

### Default fused hot path (`--alignments none`, 2026-12-08, `09f3d3e`)

With the default fused VCF-only germline hot path (`--alignments none`: no chunk FASTQs, no
chunk BAMs, no `md.bam`, no `recal.bam`; transient `.nspill` streams deleted on completion;
`ApplyBQSR` streamed on the fly into HaplotypeCaller at overlap depth 4 on 512 GiB), the same
Mac Studio M5 Ultra (macOS 27.2.1, `apple-metal-ultra` settings, 36 threads, warm caches) ran
one clean run per tier and passed final-VCF exactness (`nomics dev digest --final-only`) and
zero GPU fallbacks on every run:

| Workload (fused default, `--alignments none`) | wall (s) | prep | align | markdup | BQSR | HC | peak RSS (`/usr/bin/time` / counter) | output on disk | gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **HG002 30× WGS** (350M pairs) | **1,534.5** (25m 34s) | 262.9 | 1,044.1 | 140.3 | 0.045 | 347.4 | 168.8 GB (157.2 GiB) | 231 MB | `PASS vcf` (4,773,797 records) |
| **HG002 full exome (`tier1`)** (40.9M pairs) | **151.4** (2m 31s) | 22.2 | 82.0 | 29.1 | 8.8 | 9.4 | 125.8 GB (117.1 GiB) | 2.3 MB | `PASS vcf` (42,358 records) |
| **HG002 30× chr20 (`wgs20`)** (8.29M pairs) | **79.4** (1m 19s) | 8.6 | 50.1 | 3.3 | 0.004 | 23.9 | 65.0 GB (60.6 GiB) | 6.2 MB | `PASS vcf` (125,153 records) |
| **HG002 `tier0` + `--reports --wes`** (495k pairs) | **16.0** | 1.0 | 4.1 | 0.3 | 5.8 | 4.9 | 24.8 GiB counter | 15 MB (incl. reports) | `PASS vcf` (1,047) + **26/26** `qc_run_gate` |

Notes on the 2026-12-08 fused runs:
- **30× WGS:** `stages.tsv` `TOTAL` is **1,534.5 s** (process wall `1,535 s`), **−72.7 s (−4.5%)**
  below the `8424b87` 41/41 diagnostic median (`1,607.2 s`). `bqsr` drops from `62.9 s` to
  `0.045 s` (stream setup): `open_recalibrated_stream` processed `703,470,853` reads and emitted
  `676,643,121` across 8 apply threads (`141.8 s` busy), completely hidden behind HaplotypeCaller
  (`347.4 s`, overlap depth 4, `+15.9 s` vs reading `recal.bam`, net `−47 s` across BQSR + HC).
  Alignment dropped `−30.4 s` (`1,074.5 → 1,044.1 s`). Only the final `231 MB` VCF and
  `stages.tsv` remain on disk. `powermetrics` SoC telemetry (CPU + GPU + ANE, `soc-telemetry`
  class, separate from wall-meter readings), integrated over each sample's reported elapsed
  duration (`1,461` samples covering `1,534.6 s` elapsed), measured **`78.1 Wh`** (`183.3 W`
  avg, `329.4 W` peak), compared with **`82.9–83.0 Wh`** (`82.96 / 82.92 / 83.03 Wh`) on the
  three `8424b87` diagnostic runs under the same elapsed-time integration (the `79.0–79.1 Wh`
  column above used a fixed 1 s/sample sum; the fourth `8424b87` sealed record reported
  `82.9 Wh`). Wall-meter PDU readings were not recorded for this single run; the `129 Wh`
  wall-meter figure remains tied to the 2026-12-04 41/41 batch above.
- **Exome (`tier1`):** `151.4 s` (2 min 31 s), down from `164 s` diagnostic median at `f133eba`
  (`−7.7%`). In-memory exome runs still record `bqsr` separately (`8.8 s`, no BAM written).
- **Fused `--reports --wes`:** `reports` post-stage tail was `0.002 s` on `tier0` with zero BAMs
  written, passing all 26 `qc_run_gate` checks (`2` FastQC HTML pages out of scope).
- **Single-run scope:** Each 2026-12-08 row is one clean run (no wall-meter batch, no repeated
  median yet), gating final VCF (plus 26/26 QC reports on `tier0`). Full 41/41 stage-boundary
  verification on this hardware remains the 2026-12-04 3-run median + sealed evidence record above.

## M4 Pro on macOS 27.3

The local machine has 14 CPU cores, 20 GPU cores and 24 GiB of unified memory.
Xcode 27.2 (27B52) compiled the Metal sources with compiler 32023.922.4,
targeting Metal 3.1 and macOS 15.0. If the component is missing, install it with
`xcodebuild -downloadComponent MetalToolchain`. The build detects the placeholder
compiler and selects Xcode’s separate Metal toolchain when needed.

### Reproduce the local FASTQ gate

With the tier0 inputs and references under `~/omics`, run each arm with a fresh output directory.

```sh
scripts/mac_tier0.sh cpu /tmp/tier0-cpu
scripts/mac_tier0.sh metal /tmp/tier0-metal
```

Both arms use 14 threads on this machine. The Metal arm runs two-pass seeding,
mate rescue and fused extension. HaplotypeCaller uses the CPU’s FP64 PairHMM
implementation. The harness enables stage intermediates and checks the committed
sarek manifest. It leaves the contended per-lookup timing counters off unless
`NOMICS_TIMING` is set. Use `NOMICS_DENSE_SA_INTERVAL=4` to compare the existing
dense cache and `NOMICS_GPU_EXTEND=0` to measure Metal seeding and rescue alone.

### FASTQ to VCF

Three process launches per arm used the pinned Rust 1.99.1 release build.
The order was CPU, Metal, Metal, CPU, CPU, Metal, with the same original BWA SA,
reference, BED, known-sites cache and thread count. Wall time includes index
loading, prep, alignment, markdup, BQSR and HaplotypeCaller. Build time and
the subsequent digest pass are excluded. Peak RSS comes from macOS
`/usr/bin/time -l` and is expressed in decimal GB.

| Tier0, 495,559 HG002 pairs | Process wall (s) | Median alignment (s) | Peak RSS range (GB) | Reference gate |
|---|---|---:|---:|---|
| CPU | 12.56, 12.39, 12.58 | 7.18 | 8.76–8.97 | 41/41 each |
| Metal | 10.48, 10.16, 10.54 | 4.72 | 10.15–10.30 | 41/41 each |

Metal was **1.20× faster end to end** and **1.52× faster in alignment** at the
medians. The golden includes all 1,047 VCF records. The Metal logs recorded
successful GPU warm-up and no failed launches falling back to CPU.

In the exploratory runs, interval 4 loaded a 13.7 GB index and interval 0
loaded 5.6 GB. Fused Metal with interval 4 took 14.52 s. Loading the smaller
index pays on this half-million-pair fixture. Denser sampling trades startup
time and memory for faster individual SA lookups on larger inputs. An 8,192-read
extension tile gave no improvement here over the existing 65,536-read setting.
The earlier M4 Max whole-genome measurements used a different host and sample.

### Calling a full exome from a recalibrated BAM

For one BED group read from a BAM, on hosts with at most 32 GiB of memory or
with `NOMICS_HC_PER_CONTIG=1` (`=0` turns it off), the caller collects and consumes
one contig at a time in BAM dictionary order. The collector writes the header
directly into the batch it hands to `RecordSet`. VCF downsampling and QD
annotations share the Java RNG across contigs, including its cached Gaussian.
In gVCF mode only downsampling draws from it. Deletion spans and reference
blocks end at contig boundaries.

| Input and mode | Caller wall (s), one run | Peak RSS (GB) | Reference gate |
|---|---:|---:|---|
| HG002 tier1 recal BAM → VCF | 30.83 | 6.64 | 42,358 records, normalized digest identical |
| Same BAM → gVCF | 46.12 | 6.40 | 1,713,854 records and normalized header identical |
| Generated gVCF → joint VCF | | | 42,362 records and normalized header identical |

The single-group exome controls were stopped under swap pressure, so there is
no completed before/after caller speed ratio. The full-exome measurement begins
at the supplied recalibrated BAM. The initial end-to-end FASTQ qualification on this host
covered tier0. The chromosome 20 qualification appears below. A separate HCC1395 tumour-normal chr21 smoke gate on the Metal
build matched 38 Mutect2 records, header, stats, F1R2 and orientation priors.
That caller uses the CPU on this host.

### Mate rescue

The Metal kernel specializes the recurrence when all 32 lanes own a full set of
columns. It carries the score and leftmost tied column in one shuffle and shares
the second-best endpoint search across the simdgroup. The original CUDA
derivation in `ksw.cu` defines the merge and tie rules used by both backends.

Five alternating release runs of the original and revised kernel used
`ksw_bench <align2.bin> 14`, with 8,192 calls per batch and identical captured
jobs. Times below are medians in milliseconds. GPU total includes packing and
waiting. CPU times are from the revised binary’s CPU arm. The kernel experiment
used the system Rust 1.100.0 compiler.

| Capture | Calls | CPU, 14 threads | Original Metal kernel | Revised Metal kernel | Revised Metal total |
|---|---:|---:|---:|---:|---:|
| Exome | 62,000 | 166 | 149 | 96 | 112 |
| Genome slice | 70,248 | 310 | 273 | 168 | 194 |

All seven result fields matched on every call. The synthetic Metal tests also
cover all five widths, 4 kb windows, band retries and scoring fallback. A trial
that polled the stop condition every 16 wavefront steps yielded inconsistent
gains and was discarded.

### M4 Pro chromosome 20 qualification and index selection

The input is the original HG002 30× chromosome 20 slice used for Sarek
`wgs20-20261010-r1`. It contains 8,288,993 raw read pairs. The independent
manifest in `reference/wgs20-20261010-r1.digest.tsv` was computed from that
run's fastp task, the twelve BWA task BAMs and the published markdup, BQSR
and HaplotypeCaller outputs. The qualification uses the run's scatter order,
reference read-group path and the existing stage normalizers. Raw inputs on
this Mac are in `~/omics/data/wgs_chr20`. Run from the repository root with
the pinned Rust toolchain and Xcode Metal compiler:

```sh
export PATH="$HOME/omics/build/rust-1.99.1/bin:$PATH"
scripts/mac_germline.sh wgs20 metal
scripts/mac_germline.sh wgs20 cpu
```

On this 24 GiB Mac, seed dispatches of 16,384 reads use 96 MiB of scratch
for the 64-entry list and 192 MiB for the 128-entry retry. The prior dispatch
used 768 and 1,536 MiB, respectively. The first diagnostic with the prior
scratch sizes, two batches and the larger extension and rescue buffers was
stopped after its HostBuf counter reached 21.8 GB. The bounded diagnostic
used three extension lanes, 8,192 reads per tile, 64 MiB rescue launches and
one batch in flight. Its HostBuf counter settled at 8.38 GB. These are
library allocation counters. Process peak RSS was 13.90 GB.

With the original SA and diagnostic counters on, the full slice took 553.60 s
and passed all 41 stage digests, including 125,153 VCF records. In 1,992
fused tiles, CPU chaining accounted for 553.2 summed tile-seconds and the
extension kernel for 113.3 summed tile-seconds. The seed kernel accumulated
54.5 s and the mate-rescue kernel 63.7 s. These overlapping times cannot be
added to obtain wall time. A two-chunk diagnostic found the seeder spent
25.76 s waiting to hand work to the aligner and 0.62 s waiting for reads.

The index experiment replayed prepared chunks 0001 and 0007 from the same
run. Index loading preceded the timed alignment stage. Each arm's two mapped
BAMs matched the independent normalized digests, including record order.
The following measurements are one launch per configuration with diagnostic
counters off.

| Backend, 14 threads | SA interval | Index load (s) | Alignment (s) |
|---|---:|---:|---:|
| CPU | Original | 1.09 | 83.08 |
| CPU | 4 | 4.97 | 68.57 |
| Metal, one batch | Original | 1.08 | 64.43 |
| Metal, one batch | 4 | 5.55 | 51.98 |
| Metal, two batches, ten workers per batch | Original | 1.06 | 53.24 |
| Metal, two batches, ten workers per batch | 4 | 4.12 | 72.21 |

With the original SA, overlapping two batches reduced alignment time by 17%.
With the 13.7 GB dense index, the same overlap increased alignment time by 39%.
The WGS20 recipe selects interval 4 with one batch. The tier0 recipe retains
the original SA.

An initial pair of uninstrumented runs used the first caller candidate, interval 4, 14 threads and the same
FASTQ, target BED, known-sites cache, scatter order and intermediate outputs.
One launch per arm, Metal followed by CPU, gave the following measurements.
Digests ran after the timed process.

| WGS20 FASTQ to VCF | Process wall (s) | Align (s) | Peak RSS (GB) | Sarek gates |
|---|---:|---:|---:|---|
| Metal | 484.25 | 369.93 | 17.42 | 41/41 |
| CPU | 525.50 | 402.70 | 15.62 | 41/41 |

Metal saved 41.25 s end to end (1.09×) and 32.78 s in alignment (1.09×).
The single whole-slice comparison measures this Mac and fixture. The
two-chunk probe ran alignment alone against gzipped prep output, while the
full workflow followed the growing prep files and wrote stage intermediates.

### Exome caller component measurements

The first PairHMM experiment shared the haplotype prefix/checkpoint plan across
the chunks of an active region, sorted checkpoint consumers once and recycled
row and checkpoint storage within a worker's read chunk. On the 3,000-record
capture (639,220 pairs) its 14-thread median was 0.300 s versus 0.284 s at
`87ae5f6`. All raw likelihood bits matched the portable implementation on
every replay. The GATK likelihood fixture also matched the retained and
disqualified read indices and per-haplotype likelihoods.

Standalone gVCF calling now finalizes each region's reads once, looks up the
per-quality reference-confidence terms and computes its three PLs on the
stack. In single-BED BAM mode on the Mac, it encodes completed contigs into
one continuous BGZF stream backed by an unlinked temporary file. After
compression succeeds, it copies those bytes to the requested destination.
The integrated joint-genotyping path still consumes its gVCF text.

Three alternating process launches per arm used the full HG002 exome BAM,
Agilent v7 BED, dbSNP and 14 threads on the same Mac. The first candidate
combined the prefix plan and the gVCF changes. Times include reference and
BAM loading, encoding and BGZF completion.

| Mode | Baseline wall (s) | First candidate wall (s) | Baseline / candidate median (s) |
|---|---|---|---|
| VCF | 31.10, 31.32, 33.39 | 30.64, 31.84, 31.90 | 31.32 / 31.84 |
| gVCF | 41.35, 41.02, 42.45 | 39.20, 39.52, 42.65 | 41.35 / 39.52 |

The six VCFs matched each other byte-for-byte, as did the six gVCFs. The
independent gates covered 42,358 VCF, 1,713,854 gVCF and 42,362 joint
records. Peak gVCF RSS ranged from 5.13–9.02 GB before and 5.11–6.64 GB
afterward. In a separate diagnostic, reference confidence on the workers
accumulated 98.3 s. The ordered tail was busy for 7.4 s, including 3.8 s
for reference confidence and block combining. Encoding and submitting output
took 0.532 s and draining BGZF and publishing took 0.031 s.

### Final FP64 caller on the M4 Pro

The final PairHMM computes emissions for the haplotype bases present in an
active region and updates its match, insertion and deletion rows in place.
The NEON implementation handles two vectors per sweep. The portable path
covers the same inputs and provides a bitwise comparison. The cache holds
up to 16 distinct bases per region before using a row-local fallback.

Five alternating launches per arm replayed the same 639,220 read/haplotype
pairs on 14 threads. The prefix-trie median fell from 0.338136 s at
`87ae5f6` to 0.242209 s (1.40×). Each likelihood matched the portable
result bit for bit. The separate GATK engine likelihood oracle also passed.

The final full-exome comparisons used the same BAM and inputs as the first
experiment. Each row gives matched process timings against `87ae5f6` from
three launches per version. All compressed outputs matched the baseline
byte for byte.

| Mode | Baseline wall (s) | Final wall (s) | Median before → after (s) | Speedup |
|---|---|---|---|---:|
| VCF | 38.45, 35.37, 34.48 | 34.35, 31.06, 30.89 | 35.37 → 31.06 | 1.14× |
| gVCF | 47.49, 45.87, 45.71 | 42.79, 40.08, 40.51 | 45.87 → 40.51 | 1.13× |

The final direct VCF matched the independent normalized digest for 42,358
records. The gVCF and joint VCF gates matched their independent references
at all 1,713,854 and 42,362 records respectively, including the headers
after the documented command-line normalization. Across these three launches,
peak gVCF RSS was 4.64–4.95 GB at baseline and 5.01–5.28 GB with the final
caller. Streaming bounds the standalone writer's retained output. Peak
process RSS on this exome increased slightly.

The tier0 integrated `nomics run --emit-gvcf` path also completed from FASTQ.
Its 251,885 gVCF records matched the independent GATK fixture. Its 1,047
joint records matched standalone genotyping of that fixture. The separate
full-exome joint comparison above uses the independent Sarek joint VCF.

### Final chromosome 20 workflow

Four launches of the final code used the same 14-thread recipes in CPU, Metal,
Metal, CPU order. Wall time includes index loading and stage outputs. All
four matched the 41 independent Sarek digests and produced 125,153 variants.

| Backend | Wall (s) | Alignment (s) | HaplotypeCaller (s) | Peak RSS (GB) |
|---|---:|---:|---:|---:|
| CPU | 559.00, 546.67 | 440.15, 436.83 | 87.47, 86.30 | 15.58, 15.90 |
| Metal | 608.15, 446.14 | 491.35, 344.94 | 94.07, 79.21 | 16.87, 17.76 |

The first final-code comparison took 559.00 s on CPU and 608.15 s on Metal. The reverse-order pair favored Metal. The winning backend changed between paired runs. Metal remains an explicit choice for this fixture. The Mac was in interactive use during these four launches, and the run order moved wall time more than the backend did, so they are not a timing comparison. The idle campaign below supersedes them.

A subsequent 6-run idle alternating A/B on `1fb177f` (2026-11-24, 14 threads, dense SA interval 4, prebuilt binaries, `caffeinate -dims`, no interactive use) passed all 41 Sarek digests on every run (`125,153` variants each). Values are in launch order (`cpu, metal, metal, cpu, cpu, metal`). Process wall and peak RSS come from `/usr/bin/time -l`:

| Backend | Launches | Process wall (s) | Median wall (s) | Alignment (s) | Median align (s) | HaplotypeCaller (s) | Peak RSS (GB) | Reference gate |
|---|---|---|---:|---|---:|---|---:|---|
| CPU | 1, 4, 5 | 513.83, 528.58, 567.74 | **528.58** | 410.42, 416.19, 456.82 | **416.19** | 81.81, 87.73, 90.76 | 15.4–15.7 | 41/41 each |
| Metal | 2, 3, 6 | 544.22, 519.43, 650.59 | **544.22** | 436.11, 410.30, 540.91 | **436.11** | 84.58, 85.57, 87.25 | 16.7–17.5 | 41/41 each |

At the medians (`528.58 s` CPU vs `544.22 s` Metal; `stages.tsv` `TOTAL` medians `528.23 s` vs `543.83 s`), Metal shows no end-to-end speedup over CPU on the 24 GiB M4 Pro `wgs20` fixture under the memory-bounded recipe (`NOMICS_BATCH_INFLIGHT=1`, 3 extension lanes, 8,192 reads/tile, 64 MiB rescue). Three runs per arm cannot resolve a difference this small. The arms overlap (`514–568 s` CPU, `519–651 s` Metal), wall time rose across the campaign (launches 5 and 6 were the slowest), and Metal held the last slot. The finding is that no Metal advantage is resolvable here, not that Metal is slower.

Each Metal log recorded GPU warm-up and no `GPU FALLBACK` line, so the Metal arm ran on the GPU throughout. It used about a third of the CPU arm's processor time (`1,952–2,003` against `5,723–6,033` user + system seconds), so under this one-batch recipe it leaves cores idle and does not finish sooner.

The campaign measured the `wgs20` recipe, which selects dense SA interval 4. The `apple-metal-compact` profile recommends the original SA (interval 0), which has no repeat measurement on this fixture. Metal stays exact (`41/41`) on `wgs20`; on this host, its repeatable end-to-end win is on `tier0` (`1.20×` at the medians, `12.56 → 10.48 s`).

### Default fused hot path on the M4 Pro (`--alignments none`, 2026-12-08, `09f3d3e`)

Single clean runs of the default fused VCF-only path on the same 24 GiB M4 Pro (14 threads,
`nomics dev digest --final-only`, zero GPU fallbacks):

| Workload (fused default, `--alignments none`) | wall (s) | prep | align | markdup | BQSR | HC | peak RSS (`/usr/bin/time` / counter) | output on disk | gate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`wgs20`** (30× chr20, SA4, bounded Metal) | **345.1** (5m 45s; 345.51 s process wall) | 12.0 | 261.4 | 6.6 | 0.009 | 72.4 | 18.67 GB (17.39 GiB) | 6.2 MB | `PASS vcf` (125,153 records) |
| **`tier0`** (original SA) | **11.9** | 0.9 | 6.2 | 0.4 | 2.1 | 2.3 | 8.70 GB (8.11 GiB) | 104 KB | `PASS vcf` (1,047 records) |
| **`tier0` + `--reports --wes`** (original SA) | **17.9** | 1.2 | 3.8 | 0.4 | 6.8 | 5.7 | 10.35 GiB counter | — | `PASS vcf` (1,047) + **26/26** `qc_run_gate` (`reports` `0.003 s`) |

Across revisions (`1fb177f` → `09f3d3e`) and run modes (diagnostic 41/41 → default fused
`--alignments none` with `ApplyBQSR` streamed on the fly into HaplotypeCaller at overlap
depth 2), M4 Pro `wgs20` was observed at **`345.1 s` stage total / `345.51 s` process wall**,
**36.5% lower (−198.7 s)** than the prior `1fb177f` diagnostic Metal median (`543.83 s` stage
total / `544.22 s` process wall; single run, no matched CPU fused repeat on the M4 Pro).

### Spark check of the shared caller changes (2026-11-19)

The caller, collector and PairHMM changes also run on the Spark. On a CUDA
release build of this branch, tier1 FASTQ to VCF passed 41/41 against a
manifest digested from the sarek tier1 run (279.4 s; `main` 84e2d58 took
280.0 s back to back), and wgs20 passed 41/41 against
`reference/wgs20-20261010-r1.digest.tsv` (182.2 s). That manifest, recomputed
from the sarek run directory, was byte-identical to the committed file.
Standalone tier1 HaplotypeCaller with the per-contig path forced on wrote VCF
and gVCF byte-identical to the whole-group path (42,358 and 1,713,854 records)
at about the same wall time, with peak RSS 7.3 GB instead of 20.4 GB.
