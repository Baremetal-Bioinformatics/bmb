# M5 Ultra sprint: baselines and experiment plan (2026-11-30)

Goal: the fastest exact `nomics run` on the Mac Studio M5 Ultra (`studio`), shipped as a hardware
profile with sealed evidence. Every change keeps 41/41 against sarek and zero GPU fallbacks, and
ships only if it beats the measured baseline (docs/METHODOLOGY.md). Unlike the October sprint
(docs/strategy/metal-sprint.md) the box is owned, so there is no 24 h clock: the constraint is
iteration speed, not rental time.

## The machine

| | M5 Ultra (studio) | M4 Max (Phase B, EC2) | Spark GB10 |
|---|---|---|---|
| CPU | 36 (12 Super + 24 Performance) | 16 | 20 |
| GPU | 80 cores, Apple10 family | 40 cores, Apple9 | GB10 |
| Memory | 512 GB (480 GiB GPU working set, 360 GiB max buffer) | 128 GB | 128 GB |
| In-place GPU sum (`nomics selftest`) | **805 GiB/s** | 433 GiB/s | 154 GiB/s |
| OS | macOS 27.2, Xcode 27.2 Metal toolchain | macOS 15.8, prebuilt metallib | Linux |

Release build of `nomics` with `--features metal`: 40 s from clean.

## Exactness gates on studio (all pass)

- `nomics selftest` / `doctor`; `bench --tier quick` 41/41.
- tier0, 6 interleaved runs (CPU, Metal ×3 each): 41/41, zero fallbacks; CPU and Metal BAMs
  byte-identical.
- Kernel oracles, dumps recorded on studio (`~/omics/oracle-studio`):
  - `ksw_bench` (GPU vs CPU-recorded `align2`): 0 / 34,983 calls;
  - `fused_bench` (CPU stand-in and GPU vs Metal-recorded launches): 0 / 2,411,734 jobs;
  - `seed_gate`, all 991,118 tier0 reads: every GPU-finished read identical to the CPU;
    overflow counts equal the M4 Pro gate (cap64 3,421; two-pass 473).

## Baselines

Harness: `studio_germline.sh` (to upstream as tier1/wgs30 cases of `scripts/mac_germline.sh`).
Persistent caches in `~/omics/cache` (dense SA interval 2, known sites), 36 threads, inputs in
the page cache, interleaved arms, `powermetrics` at 1 s. Metal arm: `NOMICS_GPU_SEED=1
NOMICS_GPU_EXTEND=fused` (Metal defaults: 6 extension lanes, two-pass seeding).

### tier1 exome (HG002 WES), commit `f133eba`

| arm | runs (s) | median | prep | align | markdup | BQSR | HC | peak RSS | avg / GPU W | Wh |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CPU | 358, 346, 342 | **346** | 19.4 | 274.5 | 31.0 | 10.9 | 10.0 | 117–121 GB | 88 / 0 | 7.9 |
| Metal | 163, 164, 164 | **164** | 19.2 | 92.4 | 31.0 | 11.0 | 10.1 | 124–126 GB | 102 / 44 | 4.4 |

- Metal is **2.11× the CPU arm end to end, 2.97× in alignment**, at 56% of the energy.
  Run-to-run spread is under 1% (Metal) and 5% (CPU, first run high).
- Against other hardware (same pipeline): M4 Max Metal 320–333 s, Spark fused 298 s. studio is
  about 1.9× the M4 Max and 1.8× the Spark.
- **Amdahl has arrived.** Prep, markdup, BQSR and HC take 71.5 s, 44% of the Metal wall, and
  they are the same on both arms. Prep (19.4 s) and markdup (31 s) are also the same as on the
  16-core M4 Max (19.8 s and 32.6 s): they do not scale with cores at all.
- The cold first run (dense-SA interval 2 cache built inside it) took 174 s.
- GPU use is verified, not inferred: every Metal log has `gpu: warmed N streams` and none has
  a `WARNING: GPU …`, `GPU … failed` or `GPU FALLBACK:` line.

Caveats: run 1 (CPU) overlapped a 17 MB/s network copy and is the slowest CPU run; the energy
columns are SoC telemetry (`powermetrics` CPU + GPU + ANE), not wall power; all runs write
stage intermediates (`--write-intermediates`), which the digest gate needs.

### wgs30 (HG002 30x, SRR14724532)

Running: Metal (profile knobs `NOMICS_GPU_EXTEND_CPU_LANES=2 NOMICS_GPU_RESCUE_SHARE=0.75`),
CPU, then Metal with `NOMICS_TIMING=1` (a profile run: timing counters cost ~12% on the M4
Max, so it does not count as a timing). That leaves n = 1 clean run per arm; a second clean
Metal run follows, and wgs30 rows are labelled single-run until then. Reference: M4 Max
4,592 s Metal vs 10,161 s CPU; Spark 4,003 s.

### wgs30 CPU arm, run 1 (single run)

4,464 s (prep 325, align 3,813, markdup 174, BQSR 71, HC 402; stage times overlap because align
follows prep's chunks), 41/41, peak RSS 103 GB, 143 Wh SoC energy (avg 121 W).
**Metal vs CPU on studio: 2.23× end to end, 2.86× in align, 62% of the energy.** (M4 Max: 2.21×,
2.81×.)

### wgs30 Metal, run 1 (single run; profile knobs `CPU_LANES=2 RESCUE_SHARE=0.75`)

| stage | s | GPU busy (mean) | samples ≥ 95% busy | CPU W |
|---|---:|---:|---:|---:|
| prep (align follows the chunks) | 197 | 48% | 1% | 77 |
| align | 1,335 | **65%** | 24% | 121 |
| markdup (+ BQSR tables) | 176 | 0 | | 152 |
| BQSR apply | 73 | 0 | | 130 |
| HaplotypeCaller | 415 | 0 | | 148 |
| **total** | **2,004** (33.4 min) | | | |

41/41, zero fallbacks, peak RSS 114 GB, 89 Wh SoC energy (avg 168 W, peak 312 W).
Run 2 (clean): **1,991 s** (prep 195, align 1,343, markdup 174, BQSR 70, HC 402), 41/41, zero GPU
failures. **wgs30 Metal baseline: 1,991–2,004 s, ~2,000 s (spread 0.7%).**
Against other hardware: M4 Max 4,592 s (**2.29×**), Spark 4,003 s (**2.0×**).

**The GPU bound moved.** On the M4 Max at 30x the GPU was 94–100% busy and the winning knobs
moved work back to the CPU. On studio the GPU averages 65% during align and is saturated in only a
quarter of the samples. Whether the CPU is the new bound is **not yet known**: CPU power in
align is 121 W on both arms, and on the CPU arm align is certainly CPU-bound, so 121 W is
probably the chip's full-load draw on this memory-heavy work, not a sign of idle cores. Phase 1
must measure per-core residency directly. Two readings and what each predicts:
- *CPU-bound align* (chaining, CPU extension lanes, overflow seeding): moving work to the GPU
  pays, so S3 goes the other way from the M4 Max (rescue share up to 1.0, CPU extension lanes
  to 0) and GPU offload of CPU align work (Phase 3) moves up.
- *Pipeline-depth-bound* (neither side full): S5 (batch size, batches in flight) and S2
  (extension lanes) pay.
Both start with the same cheap screen (S3 and S5 on wgs20), which tells them apart.

### wgs30 Metal with `NOMICS_TIMING=1` (profile run, 2,242 s; counters cost ~12%)

41/41, zero GPU failures. **Align is CPU-bound:** the seeder waited 771 s on the aligner queue
(and 154 s on the reader). GPU time: seed kernel 451 s, rescue kernel 394 s (599 M calls), fused
kernel 679 s. Per fused GPU tile (9,524 tiles, lane-seconds, summed across the 6 lanes):

| phase | s | share | where |
|---|---:|---:|---|
| chains | 4,938 | 41% | CPU: seeds → chains (dense-SA lookups) |
| replay | 3,351 | 28% | CPU: `align1_extend` rebuilt from fused results |
| execute | 1,731 | 14% | GPU kernel 679 s + launch/wait |
| plan | 1,131 | 9% | CPU |
| pack + post | 875 | 7% | CPU |

The 2 CPU extension lanes added 5,141 lane-seconds (2,116 tiles). Rescue sent every planned
call to the GPU; `RESCUE_SHARE=0.75` moves a quarter of pairs' rescue into CPU pairing instead.
GPU tiles spend ~85% of their time in CPU phases, so more GPU lanes only help while those CPU
phases have cores to run on.

**First screen, ranked** (wgs20 after the fidelity check, winners confirmed on wgs30):
1. `NOMICS_GPU_EXTEND_CPU_LANES` 2 → 0, and `NOMICS_GPU_RESCUE_SHARE` 0.75 → 1.0: hand CPU work to
   the GPU, which has ~35% headroom.
2. `--dense-sa-interval` 2 → 1: chaining is the largest phase and its cost is SA lookups;
   512 GB affords the ~32 GB interval-1 cache.
3. `NOMICS_GPU_EXTEND_LANES` 6 → 8, 10, after 1–2 free cores.
4. Thread count and `NOMICS_ALIGN_WORKERS` (36 vs 48 oversubscribed), now that align is the
   CPU bound.

**Code levers re-ranked:** (a) the replay phase (28%): it rebuilds each read's extension on the
CPU from fused results; cheaper reconstruction, or emitting what `align1_extend` needs from the
kernel, cuts it directly. (b) chaining (41%): SA interval first (no code), then GPU chaining if
it stays dominant. (c) HC (415 s, 19–21% of the wall, GPU idle) and markdup (176 s). The post-align stages (markdup, BQSR, HC: 664 s, 33% of the wall)
run with the GPU idle; HC (415 s) is the largest of them.

## Objective: wgs30 wall time (confirmed 2026-11-30)

Exome and whole genome pull in different directions. On the exome, the largest remaining
pieces are CPU-only stages (prep and markdup, 31% of the Metal wall). At 30x on the M4 Max the
GPU was the bound and alignment was 70% of the run, so Metal kernel work pays there. The
headline target is **wgs30 wall time**; CPU-stage wins are taken as they come, since they help
both. Consequence for Phase 2: the exome is the fast screen, but a knob is only kept on wgs30
evidence, and GPU-saturation knobs (S2, S3, S5) are screened on wgs30 directly once the
profile shows the GPU is the bound.

## Experiment plan

Rules for every experiment:
- **Gate:** 41/41 and zero GPU fallbacks, or the result does not count. Kernel changes also
  replay the oracle dumps with 0 mismatches.
- **Timing claim:** at least 3 interleaved runs against the current best, median reported with
  the spread. Keep a change only if the median moves more than 2% (the exome spread is <1%).
- **Iterate on wgs20, confirm on wgs30.** wgs20 is the 30x chr20 slice (~1/12 of the genome,
  whole-genome mode, golden `reference/wgs20-20261010-r1.digest.tsv`, `scripts/mac_germline.sh
  wgs20`). Same depth as wgs30, so per-batch GPU/CPU balance should carry over, at a fraction of
  the run time. Override the harness's M4 Pro memory defaults on studio (`NOMICS_BATCH_INFLIGHT=1`,
  `NOMICS_GPU_EXTEND_LANES=3`, `NOMICS_GPU_EXTEND_READS=8192`, `NOMICS_RESCUE_LAUNCH_MB=64`).
  **Fidelity check first:** run wgs20 with the wgs30 baseline settings and compare stage
  fractions and GPU busy time with the wgs30 profile run. If they match, wgs20 is the screen;
  if not, screen on wgs30 directly. The exome stays the screen for CPU-stage work (prep,
  markdup), where it is fastest (~3.5 min a run).
- A wgs30 run is ~1 h+: it confirms winners (3 runs for the final candidate, 1 per
  intermediate step) and settles knobs where wgs20 and wgs30 disagree.
- One variable at a time in screens, then a small factorial over the 2–3 winners.

### Results log

**Screen 1 (wgs20, 2026-11-30, `f133eba`, harness v2, interleaved, all 41/41, zero GPU failures)**

| config | wall (s) | median | align median | GPU busy in align | peak RSS |
|---|---|---:|---:|---:|---:|
| A: `CPU_LANES=2 RESCUE_SHARE=0.75` (profile) | 93.1, 93.5, 92.6 | 93.1 | 53.7 | 59% | 52–54 GB |
| **B: `CPU_LANES=0 RESCUE_SHARE=1.0`** | 89.3, 88.9, 89.0 | **89.0 (−4.4%)** | **50.0 (−7%)** | 73% | 52–54 GB |
| B + `--dense-sa-interval 1` | 89.1, 89.3, 89.0 | 89.1 (±0) | 49.0 (−2%) | | 68–71 GB |

- **E1: keep B.** Handing the CPU extension lanes and the rest of rescue to the GPU wins with
  no overlap between the arms. Consistent with CPU-bound align.
- **E2: reject SA interval 1** for now: align −2%, wall unchanged, +16 GB. Re-test only if
  chaining becomes the clear bound after other changes.
- **Fidelity: wgs20 is a valid screen for align knobs.** Fused-tile phase shares match wgs30
  (chains 39 vs 41%, replay 35 vs 28%, execute 18 vs 14%), the CPU/GPU tile ratio matches (0.47 vs
  0.43), and the seeder waits on the aligner for the same share of align (53 vs 50%). It is not
  a screen for post-align stages: HC is 33% of wgs20 vs 20% of wgs30, markdup 5% vs 9%.

**wgs30 confirmation of B (single run): 1,857 s vs ~2,000 s baseline, −7.1%** (align 1,207 vs
~1,340 s, −10%; prep 191, markdup 174, BQSR 71, HC 402), 41/41, zero GPU failures. The gain is
larger at 30x than on wgs20 (−4.4%).

**Screen 2 (wgs20, on top of B, 2 reps each, stage TOTAL in s, all 41/41)**

| `NOMICS_GPU_EXTEND_LANES` | 6 | 8 | 10 | 12 | 16 |
|---|---|---|---|---|---|
| runs | 89.9, 88.9 | 90.3, 90.2 | **86.2, 86.1** | 90.2, 85.2 | 87.1, 89.6 |
| peak RSS | 52 GB | 52–53 GB | 62 GB | 58–62 GB | 61 GB |

| threads | 30 | 36 | 44 | 52 |
|---|---|---|---|---|
| runs | 89.2, 88.9 | 88.9, 89.0 | 88.1, 87.7 | 88.4, 89.5 |

- Lanes: 10 is −3.5% and repeatable; 12 and 16 are bimodal (some runs as fast as 10, some as
  slow as 6), which suggests a scheduling interaction above 10, not a smooth curve. Confirming
  10 vs 6 with 3 interleaved reps, then on wgs30.
- Threads: 44 is −1.2%, below the 2% bar; not adopted. Revisit after code changes shift the
  CPU balance.

**Screen 3: lanes 10 vs 6 on top of B**
- wgs20, 3 interleaved reps: L6 89.0, 89.0, 88.8 vs **L10 86.2, 86.8, 86.3 (−3.1%)**, align
  50.0 → 47.0 s, peak RSS 52 → 62 GB.
- **wgs30, single run: B + L10 1,897 s vs B 1,857 s (+2%)**: align 1,247 vs 1,207 s, prep 229 vs
  191 s. wgs20 and wgs30 disagree, so per the rules wgs30 settles it; replicates of B and B + L10
  are running (B ×2 more, B + L10 ×1 more).
- **Fidelity limit found:** wgs20 predicts the direction of work-placement knobs (E1) but not
  of in-flight depth (lanes). Depth knobs get screened on wgs30 directly.

**wgs30 replicates (2026-12-01), all 41/41, zero GPU failures**

| config | runs (s) | median | align |
|---|---|---:|---:|
| baseline (profile knobs) | 2,004, 1,991 | ~2,000 | ~1,340 |
| **B** | 1,857, 1,851, 1,854 | **1,854 (−7.3%)** | 1,202–1,207 |
| B + lanes 10 | 1,897, 1,869 | 1,883 | 1,215–1,247 |

**Current best (tuning only, no code): B = `NOMICS_GPU_SEED=1 NOMICS_GPU_EXTEND=fused
NOMICS_GPU_EXTEND_CPU_LANES=0 NOMICS_GPU_RESCUE_SHARE=1.0`, 6 lanes, SA interval 2, 36 threads:
wgs30 1,854 s (30.9 min), spread 0.3%.** Lanes 10 rejected on wgs30. Against other hardware:
M4 Max 4,592 s (2.48×), Spark 4,003 s (2.16×). Remaining wall: align ~1,200 s (65%), HC 402 s
(22%), markdup 174 s, prep ~190 s (overlapped), BQSR 70 s. Knob screening has reached
diminishing returns; the next gains are code (replay 28% and chaining 41% of fused-tile time,
then HC). **Superseded by the review below: the replay/chaining shares describe A, not B, and
two no-code levers are untested.**

### Independent review (2026-12-01: Fable 5.2, GPT-6.2 Astra; read-only, from saved evidence)

Both reviewers agree that the objective is right, the gates were applied correctly, all runs
are 41/41 (re-grepped for every failure string in the source), and B's win is real. Both find
the next step was aimed at the wrong bound. Corrections, checked against the raw logs:

1. **Under B, align is GPU-saturated.** GPU active residency over the align window (samples
   250–1150): A 81.5% / 82.2%, **B 98.3% / 98.3%**. Under B, 23/36 cores are busy (A: 32–33).
   The "65% busy, ~35% headroom" reading came from a mis-windowed stage table (prep overlaps
   align; the table laid stages end to end). True align under A is 76% GPU, 81% after prep ends.
   The chains 41% / replay 28% profile is of A. Residency is time-active, not occupancy, so "GPU
   is the bound" is still a hypothesis until a Metal trace of B.
2. **Align is input-starved for the first ~190 s.** Prep deals round-robin to 12 chunks and a
   whole genome follows one (`mem.rs:2449`, `docs/strategy/align-follow-chunks.md`): ~149k
   pairs/s with 12/36 cores and 57% GPU, against ~245k after prep. `NOMICS_FOLLOW_CHUNKS=2,3` is
   untested (estimate 75–100 s, ~+21 GB per extra chunk; Fable, derived from logs).
3. **The S3 grid was never run.** E1 moved `CPU_LANES` and `RESCUE_SHARE` together; the
   midpoints (`CPU_LANES` 1, 2 at share 1.0; share 0.85–0.95 at 0 lanes) are untested on wgs30.
4. **wgs20 is not a valid screen under B**: GPU 76% and 17 cores busy (neither side saturated)
   vs 99% and 23 on wgs30. Screen align knobs on wgs30.
5. **Lanes 10's +2% was mostly a prep outlier** (prep 229 s vs ~190 s). The clean replicate is
   +0.8%. Rejecting it stands (no gain).
6. **Protocol:** baseline n = 2, run hours before B, not interleaved. The internal control holds
   (markdup, BQSR and HC within 1% across A and B; the whole delta is align 1,343 → 1,202 s), but
   the release claim needs ≥3 interleaved A/B pairs reported as paired differences.
7. **Energy was under-integrated.** Integrated over actual sample durations: A 93.4 Wh, CPU
   150.6 Wh, **B 80.0 Wh** (not 89 / 143).
8. **Post-align (~650 s, 35%) is under-occupied.** In markdup, 21/36 cores are busy; pass 2
   (113 s) coincides with 113 s of BQSR-table-builder busy time, so that consumer likely bounds
   it (`pipeline.rs:2514`). The markdup/align overlap is off on the spilled whole-genome path
   (`pipeline.rs:2163`). In HC, 27/36 cores are busy. HC on the GPU is not an exact lever on
   Metal (FP64 PairHMM; the hybrid path is CUDA-only). A 10% HC cut is ~40 s, above the bar.
9. **Exactness coverage:** wgs30 hit 6 `chain2aln` and 2 fused band retries; wgs20 hit 0, and the
   oracle dumps are tier0 only. `fused_bench` replays kernel launches, not host planning or
   replay. Any replay, chaining or kernel change needs a wgs30 41/41 and CPU differential tests
   (ties, overflow, band retries, long queries). Parallelising the BQSR table builder risks
   reordering FP sums (suspected).
10. **The objective includes gate-only I/O**: every timed run uses `--write-intermediates`.
    Decide the headline mode and time one run without.

### Profile of B on wgs30 (2026-12-01, `phase2-20261201/p0-B-profile`, NOMICS_TIMING=1)

2,045 s with counters on (align 1,314, markdup 195, HC 459); 41/41, gate PASS (harness v3).

- **Fused tiles (11,640, all GPU, lane-s):** chains 3,654 (34%), **execute 3,278 (31%)**, replay
  2,434 (23%), plan 718 (7%), pack + post 513 (5%). The kernel itself is 932 s, so ~2,350
  lane-s of execute is waiting for a busy GPU. Under A, execute was 14%.
- **GPU kernel time (CPU-side, commit to complete):** seed 488 s (104 s of it the cap-128
  retry), rescue 588 s (A: 394 s; share 1.0 sends all rescue there), fused 932 s. That is
  2,008 s of kernel time inside 1,314 s of align.
- **Metal trace (20 s at t = 500 s):** the GPU was busy 94% of the time with command buffers from
  ~1.8 queues overlapping. The default Metal System Trace counter set on M5 captures only "RT
  Unit Active", so occupancy and limiters need a custom counter template (follow-up).
- **Seeder waits:** aligner queue 322 s (A: 772 s), reader 148 s.
- **Reading:** B balances the two sides: the GPU is near-saturated, and chaining is still the
  largest CPU phase. Cutting GPU kernel time (rescue, fused, and seed retry) is now worth more
  than CPU replay.
- **CPU samples (30 s each):**
  - Steady align: `mem_chain_from` 20% of busy samples, `unpack_2bit` 10%, `chain2aln` 9%,
    `Bwt::occ`/`occ4` 8%, `mem_chain_flt` 7%, `sort_dedup_patch_core` 5%,
    `fetch_seq`/`get_seq` 5%, `global2` 3%. `unpack_2bit` + `fetch_seq` (~15%) is reference
    unpacking. A byte-unpacked reference (~3.1 GB) is cheap on 512 GB and exact by
    construction: a candidate lever.
  - Markdup pass 2: ~23 thread-equivalents busy. The BQSR `TableBuilder::add` `par_chunks`
    closure (~4 threads), deflate (~4), `context_keys` (~2), inflate (~1.5), and ~3.6 threads
    in mutex wait. **99,329 threads were created in 30 s** (~3,300/s): per-chunk thread spawn
    plus `mprotect`/`madvise` stack churn. A persistent pool is a candidate.
  - HC: ~20 thread-equivalents busy (of 36); `precompute_activity` and the
    PairHMM `row_neon_in_place` dominate. 4,192 threads created in 30 s.

### Phase 2 screens on wgs30 (2026-12-01, `phase2-20261201`, harness v3, B base)

Every run: 41/41 (no-intermediates run: 17/17 non-chunk rows), gate PASS, zero GPU failures.
Wall-plug energy is from PDU outlet 19 (HA, ~1 sample/min, ±5%) over the run window.

| run | wall (s) | prep | align | markdup | BQSR | HC | peak RSS | wall Wh |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| B (s04, s08, s11, s15) | 1,856, 1,850, 1,848, 1,854 | 190 | 1,203 | 174 | 70 | 402 | 115 GB | 125.5, 118.2, 127.5, – |
| s01 B (contaminated by xctrace export) | 1,910 | 247 | 1,261 | | | | | |
| **follow 2 chunks** | 1,797 | 211 | 1,144 | 175 | 70 | 405 | 143 GB | 127.2 |
| **follow 3** | **1,765, 1,760** | 218 | 1,108–1,113 | 175 | 70 | 403 | 157 GB | 128.1 |
| follow 4 | 1,777 | 216 | 1,128 | 175 | 70 | 401 | 156 GB | 121.2 |
| follow 6 | 1,758 | 217 | 1,110 | 173 | 70 | 402 | 158 GB | 123.8 |
| CPU lanes 1 | 1,842 | 191 | 1,193 | 174 | 70 | 403 | 115 GB | 133.0 |
| CPU lanes 2 | 1,814 | 190 | 1,166 | 174 | 69 | 402 | 115 GB | 133.5 |
| rescue share 0.9 | 1,833 | 191 | 1,184 | 174 | 71 | 401 | 114 GB | 135.2 |
| `NOMICS_BQSR_IN_MARKDUP=0` | 1,876 | 189 | 1,204 | **137** | 127 | 406 | 115 GB | 129.9 |
| no `--write-intermediates` | 1,840 | 189 | 1,190 | 175 | 71 | 401 | 115 GB | 120.2 |

- **Follow chunks: −5.0% (follow 3, n = 2), flat from 3 to 6.** Align −94 s, as the review
  predicted (75–100 s); prep +28 s but hidden; +42 GB peak RSS. Being sealed against B
  (interleaved triplets, queue3).
- **CPU lanes 2 at share 1.0: −2.2% (n = 1)**, at +8% energy. Combined with follow 3 in queue3.
- **BQSR in markdup:** separating it cuts markdup pass 2 from 114 to 77 s, so the in-markdup
  table builder bounds pass 2 by ~37 s; the separate pass costs 54 s. Fix in code: parallelise
  the in-markdup builder (Phase 3, ~2%).
- **Intermediates cost ~12 s (0.6%)**: the headline keeps them on (fully gated).
- **B is stable:** 5 clean runs at 1,848–1,857 s (0.5% spread).
- **Energy:** B ≈ 124 Wh at the wall per 30x genome (mean ~240 W), against the Spark's
  172–176 Wh (kanban T2-04): ~28% less energy at 2.2× the speed. Wall ≈ 1.55× the
  `powermetrics` package energy (~80 Wh).
- **Ops:** the disk (3.6 TiB) filled at s05 (each wgs30 run left ~210 GB). The harness now deletes
  BAMs, chunks and spill after a PASS gate, and the queues check free space.

### Sealing round (2026-12-01 17:01–22:46, queue3, interleaved triplets, all 41/41, gate PASS)

| triplet | B | follow 3 | **follow 3 + CPU lanes 2** | combo − B | combo − follow 3 |
|---|---:|---:|---:|---:|---:|
| t1 | 1,853 s / 126.6 Wh | 1,759 / 124.5 | **1,732 / 129.3** | −121 s (−6.5%) | −27 s (−1.5%) |
| t2 | 1,853 / 128.9 | 1,763 / 127.1 | **1,720 / 122.4** | −133 s (−7.2%) | −43 s (−2.4%) |
| t3 | 1,852 / 126.1 | 1,756 / 124.2 | **1,712 / 124.9** | −140 s (−7.6%) | −44 s (−2.5%) |
| median | 1,853 | 1,759 | **1,720** | **−7.2%** | **−2.4%** |

Combo stages: prep 247–256 s (hidden), align 1,064–1,086 s, markdup 174, BQSR 70, HC 401;
peak RSS 168–173 GB. Wall energy is the same within the ±5% PDU noise for all three
(~122–129 Wh), so the speed costs no energy.

**Current best (no code): `NOMICS_GPU_SEED=1 NOMICS_GPU_EXTEND=fused NOMICS_FOLLOW_CHUNKS=3
NOMICS_GPU_EXTEND_CPU_LANES=2 NOMICS_GPU_RESCUE_SHARE=1.0`, 6 GPU lanes, SA interval 2, 36
threads: wgs30 1,720 s (28.7 min), −7.2% paired vs B, −14% vs the M4 Max profile baseline (~2,000 s).
~125 Wh at the wall per genome (Spark: 172–176 Wh at 4,003 s).** Candidate for
`apple-metal-ultra.tsv`.

**Revised next steps** (supersede the Phase 3 order below):
1. *(Done 2026-12-01, see "Profile of B on wgs30".)* Profile B on wgs30: `NOMICS_TIMING=1`,
   plus a ~30 s Metal System Trace and a CPU sample during steady-state align.
2. *(Done 2026-12-01; the winner ships as `apple-metal-ultra`.)* No-code screens on wgs30: `NOMICS_FOLLOW_CHUNKS` 2, 3; S3 midpoints; `NOMICS_BQSR_IN_MARKDUP=0`;
   one run without intermediates. Then interleaved A/B pairs to seal the new best.
3. If the GPU bound is confirmed: GPU kernel time (A profile: seed 451 s with 96 s of retry,
   rescue 394 s, fused 679 s), with the oracle dumps re-recorded at wgs30 scale.
4. Post-align occupancy: the markdup table-builder consumer and HC scheduling, after a CPU sample.
5. Replay and chaining only if the CPU becomes the bound again.

### Phase 1: profile (one run each, ~2 h)

Before tuning, find where the Metal run's time goes on this machine. The M4 Max profile does not
transfer: 36 cores and 80 GPU cores move the balance.

1. `NOMICS_TIMING=1` on exome and wgs30: per-batch seed / rescue / fused GPU time vs CPU align
   time; GPU busy fraction.
2. GPU residency and frequency from `powermetrics --samplers gpu_power` (1 s): is the GPU idle,
   partly busy, or saturated during align?
3. CPU: per-core residency (Super vs Performance clusters), to see whether align's CPU work is
   using all 36 cores and whether the non-align stages are single-threaded.
4. `xctrace record --template 'Metal System Trace'` attached for ~30 s of exome align: queue
   gaps, encoder overlap, occupancy per kernel on Apple10.
5. A plain CPU sampler (`sample` or `xctrace` Time Profiler) over prep and markdup, to find
   what serialises them.
6. One exome run without `--write-intermediates` (VCF digest only): how much of prep and
   markdup is writing stage intermediates rather than real work. "Does not scale with cores"
   is so far a two-machine inference with intermediates on.

Output: a time-attribution table for exome and wgs30 that orders Phase 3.

### Phase 2: knob screens, no code (exome, then wgs30 confirm; ~1 day)

| # | Knob | Values | Hypothesis |
|---|---|---|---|
| S1 | `--threads` / `NOMICS_ALIGN_WORKERS` | 24, 30, 36, 48 | Oversubscription and the Super/Performance split may favour fewer or more threads |
| S2 | `NOMICS_GPU_EXTEND_LANES` | 4, 6, 8, 12, 16 | 80 GPU cores want more tiles in flight than the 40-core M4 Max optimum (6) |
| S3 | `NOMICS_GPU_EXTEND_CPU_LANES` × `NOMICS_GPU_RESCUE_SHARE` | 0/2/4/8 × 0.5/0.75/1.0 | Balance CPU and GPU when the GPU saturates (wgs30) |
| S4 | `--dense-sa-interval` | 1, 2, 4 | 512 GB affords interval 1 (~32 GB): fewer BWT walks per SA lookup in chaining |
| S5 | seed kernel mode (`NOMICS_SEED_WORK*`), `NOMICS_GPU_BATCH`, `NOMICS_BATCH_INFLIGHT`, rescue tile/lanes | per code defaults ±2× | Larger batches and more in flight for a bigger GPU |
| S6 | `NOMICS_PREP_OVERLAP`, `NOMICS_MARKDUP_OVERLAP(_THREADS)`, `NOMICS_HC_OVERLAP`, `NOMICS_BQSR_IN_MARKDUP` | on/off, thread counts | Overlap the non-scaling stages with alignment instead of running them after it |

Winners become the `apple-metal-ultra` profile candidate.

### Phase 3: code levers, ordered after Phase 1

Expected order, to be re-ranked by the profile:

1. **Markdup scaling** (31 s, 19% of the Metal exome, flat from 16 to 36 cores). Find the
   serial section (BAM write and BGZF compression is a likely candidate) and parallelise or
   overlap it. CPU-only, so exactness is gated by digests alone.
2. **Prep** (19 s, flat). The tier1 FASTQs are plain gzip, so single-stream inflate is serial.
   Options: start alignment on the first decoded chunks (the whole-genome follow-chunks path),
   or parallel decode with an index pass. Exact by construction.
3. **GPU mate rescue** (largest GPU consumer at 30x on the M4 Max): two problems per
   simdgroup, or an adaptive CPU/GPU share instead of the fixed 0.75.
4. **GPU concurrency on 80 cores.** Metal has no queue priorities, so seeding, rescue and
   extension contend. Try concurrent dispatch, separate encoders, and threadgroup sizes tuned
   for Apple10.
5. **CPU align residual** (chaining, overflow seeding, `global2`): QoS placement on Super vs
   Performance cores.
6. **HaplotypeCaller at 30x** (997 s on the M4 Max, CPU FP64 PairHMM): check core scaling and
   the per-contig and overlap knobs before anything structural.

Each code lever: its own branch, oracle replay where a kernel changes, tier0 + tier1 41/41,
3-run timing, and a cross-model review (GPT-6.2 Sol) before merge. Kernel work can proceed on a
branch while studio runs knob screens, but timing runs never share the machine.

### Phase 4: lock in

- *(Done: matches 256+ GiB, ahead of the workstation profile.)* `crates/nomics/profiles/apple-metal-ultra.tsv` with the winning knobs (match on memory and
  core count so the M4 Max keeps `apple-metal-workstation`).
- Sealed `nomics-evidence/2` reports with `--energy` for quick, tier0, tier1 and wgs30.
- `bench/metal.md`: an M5 Ultra section with the final table and the residual limits.

## Fix first (small, unblock the above)

- `nomics doctor` reports "12P + 24E"; on M5 the 24 are Performance cores and the 12 Super
  cores. No thread heuristic reads the split (only `doctor` and the evidence `host` block do),
  so this is an evidence-labelling fix, not a performance one: sealed M5 reports would record
  `e_cores: 24`.
- `scripts/mac_germline.sh` now defaults `@RG DS` to `$HOME/...` (public-export scrub), so on any
  Mac the gate fails 14/41 against the committed Spark manifests unless `NOMICS_RG_DS` is set.
  Store the golden's DS next to each manifest.
- `nomics bench` puts the dense-SA cache in its workdir (a fresh temp dir unless `--workdir` is
  given) and passes no known-sites cache at all, so every sealed run builds the known-sites
  cache, and the dense SA too without a reused `--workdir` (tier0: ~58 of 61 s on studio; the
  Spark's sealed tier1 432 s vs 298 s warm). Decide: a persistent `--cache-dir` for both, and
  record cold vs warm in the evidence.
- Energy telemetry under a scoped sudoers rule: PR #109.
- Harness (from review): exit non-zero unless rc 0, 41/41, verdict PASS, Metal warm-up seen and
  zero GPU failures; add `fused extension failed` to the failure regex (it has no `GPU ` prefix);
  log prep duration and a thermal sampler per run.

## PR screens on wgs30 (2026-12-02, `screen-20261202`, current-best env, one run per arm)

Reviews before timing: lead diff read plus GPT-6.2 Sol review of each PR. No blocker in any;
all safe to time. Merge preconditions from the reviews:
- #118: reject `run_with_pool` calls from a worker of the supplied pool (deadlock); terminal
  error for every dispatched HC region on panic (pre-existing RNG-handoff hang); time the
  default two-group HC overlap.
- #116: `.recal.table` and applied-BAM parity vs main in both BQSR modes
  (`NOMICS_BQSR_IN_MARKDUP=0/1`) at 1 and 36 workers.
- #117: BWA golden gate with the flag set and unset, CPU and Metal; PR-unset timing vs main.

Each branch is built on studio before the queue (`~/src/nomics-wt/<arm>`, `~/omics/build/scr-<arm>`),
and every run is gated (41/41, verdict PASS, zero GPU failures).

| run | commit | wall (s) | prep | align | markdup | BQSR apply | HC |
|---|---|---:|---:|---:|---:|---:|---:|
| c1-main | bc4d850 | 1,725 | 257 | 1,069 | 176 | 70 | 408 |
| p1-pools (#118) | 25c6d34 | 1,741 | 254 | 1,063 | 171 | **85** | **419** |
| c2-main | bc4d850 | 1,714 | 255 | 1,066 | 173 | 70 | 402 |
| q1-bqsr (#116) | 2eb54b4 | 1,702 | 251 | 1,068 | **167** | **63** | 401 |
| c3-main | bc4d850 | 1,725 | 251 | 1,077 | 173 | 70 | 402 |
| u1-unpacked (#117, `NOMICS_UNPACKED_REF=1`) | d45b923 | 1,704 | 249 | **1,055** | 173 | 70 | 402 |
| u2-unpacked-off (#117, flag unset) | d45b923 | 1,748 | 253 | 1,099 | 173 | 70 | 403 |

- **#118: +21 s (+1.2%) vs the flanking controls; not taken to triplets.** The M4 Pro markdup
  red flag (24 → 88 s) does not reproduce on studio: markdup −3 s (pass 2 111 vs 116 s). Real
  regressions: BQSR apply +15 s (+21%; apply chunks moved to the global rayon pool, BGZF on the
  shared 36-thread codec pool) and HC +11–17 s (activity precompute now queues behind PairHMM
  work in the shared pool; two overlapped groups share 36 workers instead of 72). A rework that
  keeps only the markdup part, or gives BQSR apply and HC activity their own capacity, would
  have to be re-screened.
- Controls: 1,725 / 1,714 s (0.6% spread), consistent with the 1,720 s best.
- **#116: −17.5 s (−1.0%) vs its flanking controls (c2, c3); goes to triplets.** The systematic
  part is post-align: markdup −6 s and BQSR apply −7 s against both controls (~13 s, 0.8%), the rest
  is align noise. The recalibrator is still busy for all of pass 2 (106.4 of 106.6 s), so it still
  bounds it. Alone it is unlikely to clear 2%; it may stack with #117 (different stages).
- **#117 with the flag: −21 s (−1.2%) vs c3; align 1,055 s vs the control mean 1,070 s (−1.4%);
  goes to triplets.** The unpacked copy builds in 0.27 s (3.2 GB); peak RSS +2.5 GB. The M4 Pro
  "flat" result does not carry over to studio (SA interval 2 here).
- **#117 with the flag unset: align 1,099 s (+29 s vs the control mean), n = 1.** By inspection the
  unset path does the same work as main (same packed decode, same reverse-strand indices, one
  extra `Option` test per fetch), so this is probably align noise, but it is outside the controls'
  1,066–1,077 s; a second unset run (u3) is queued after the triplets.
- Controls so far: 1,725 / 1,714 / 1,725 s.
- Triplets queued (rotated order): main / #116 / #117 flag on, ×3, then u3.

### Triplets (2026-12-02 12:51–18:25, rotated order, all 41/41, gate PASS)

| triplet | main | #116 | Δ | #117 `UNPACKED_REF=1` | Δ |
|---|---:|---:|---:|---:|---:|
| t1 | 1,734 | 1,705 | −29 | 1,726 | −8 |
| t2 | 1,720 | 1,707 | −13 | 1,712 | −8 |
| t3 | 1,727 | 1,718 | −9 | 1,707 | −20 |
| median paired Δ | | | **−13 s (−0.75%)** | | **−8 s (−0.5%)** |

- **#116:** the post-align saving is identical in all four runs (screen + 3 triplets): markdup
  173 → 167–168 s, BQSR apply 70 → 63 s, 13 s per genome. The wall differences vary only by align
  noise. Fails the old per-PR 2% bar; under the new policy it is judged on the post-align lane.
- **#117:** align −8, −6, −21 s in the triplets (−15 s in the screen): consistent sign, ~1%, noisy.
  To be settled on the align lane.
- **#117 flag unset, second run (u3):** align 1,074 s, total 1,721 s, inside main's range
  (1,072–1,085 s), so u2's +29 s was most likely noise. **Not gated:** the queue's `timeout` killed
  its harness (GNU `timeout` signals the whole process group) after `nomics` had started; `nomics`
  finished, but the restarted queue saw no summary and re-ran u3 into the same directory, which
  failed (rc 1). u2 (flag unset) is 41/41. Fix for queues: one `timeout` per run, not one around
  the queue, and a queue must not reuse a directory that has a `run.log`.

## Release policy and short timing lanes (decided by Robert, 2026-12-02)

Whole-genome runs cannot resolve the effects now being chased: PRs move the wall 0.5–1%, while
align alone varies 1,055–1,099 s (±1.3%) run to run. Stage times are far tighter (markdup ±1–2 s,
BQSR apply ±0 s, HC ±4 s). So:

- **Per PR:** accepted on the short timing lane that covers its stage: ≥3 paired, interleaved
  reps; a gain well above that lane's measured noise; exact (stage outputs byte-identical to
  main's frozen outputs, plus the reviews' parity gates); a GPT-6.2 Sol review.
- **Per release or profile change:** the stack of accepted PRs needs ≥3 interleaved wgs30 runs
  with paired differences, a >2% wall gain, and 41/41.
- **Lanes** (all on studio, one run at a time, from one frozen `KEEP=1` main wgs30 run; each test
  works on an APFS clone of it, `cp -c`, so the frozen outputs are never overwritten):
  1. post-align: `--resume-from markdup|bqsr|hc` (~3–11 min);
  2. align: `--resume-from align` with `NOMICS_ALIGN_CHUNKS` on a 2–3 chunk subset (each prep chunk
     is a genome-wide 1/12 sample), after a fidelity check against the B profile (GPU ~98%
     residency, ~23 cores busy, fused-tile phase shares); not valid for prep-overlap knobs such as
     follow-chunks, which stay on wgs30;
  3. kernel: oracle dumps recorded from one wgs30 chunk (`ksw_bench`, `fused_bench`, `seed_gate`).
- Exactness-only work (unit tests, tier0 gates, parity checks) runs on devmac or the Spark while
  studio times; candidates go to studio in waves of short paired runs.

### Lane wave 1 (2026-12-02 19:45–23:38, `lanes-20261202`, from frozen `f0-main-keep`)

Frozen run: main bc4d850, wgs30, `KEEP=1`, 1,720 s, 41/41 (212 GB kept). Runner:
`~/omics/bin/studio_lane.sh <stage> <arm> <outdir>` (APFS clone of the frozen run, `--resume-from`,
same gate as the harness plus a byte-for-byte digest match against the frozen run); queue
`wave.sh` with one `timeout` per run. Every run below: 41/41, verdict PASS, digests identical to
the frozen run, zero GPU failures. Each slot is ~19 min (post-align) or ~13 min (align): about 8 min
of it is the 41-row digest re-hashing unchanged files (to trim).

**Post-align lane** (`--resume-from markdup`; stage seconds):

| run | markdup | BQSR apply | HC | total | Δ vs main (same round) |
|---|---:|---:|---:|---:|---:|
| v1 main (in-pipeline: 173.5 / 69.9 / 401.2) | 173.1 | 71.4 | 401.7 | 646.2 | |
| r1: main / #116 / stack | 172.8 / 166.7 / 166.7 | 71.3 / 63.4 / 63.4 | 401.3 / 404.3 / 403.2 | 645.4 / 634.4 / 633.4 | −11.0 / −12.0 |
| r2: main / #116 / stack | 172.7 / 166.6 / 166.6 | 72.9 / 63.5 / 64.0 | 402.7 / 401.8 / 401.3 | 648.4 / 632.0 / 632.0 | −16.4 / −16.4 |
| r3: main / #116 / stack | 172.3 / 167.1 / 167.0 | 73.0 / 64.5 / 63.4 | 402.4 / 401.4 / 401.9 | 647.7 / 632.9 / 632.3 | −14.8 / −15.4 |

- The lane reproduces in-pipeline stage times within ~1.5 s; main spreads 645.4–648.4 s.
- **#116 passes the post-align lane: median paired −14.8 s** (markdup −6 s, BQSR apply −8 s), far
  above the lane noise. The stack (#116 + #117) is identical here, as expected. Remaining before
  merge: the review's parity gate (both BQSR modes, 1 and 36 workers), running on devmac.

**Align lane fidelity** (`--resume-from align`, `NOMICS_ALIGN_CHUNKS=1,2,3`, main):
- Chunks align one at a time: 92.3 / 91.3 / 93.1 s and 92.1 / 91.4 / 92.0 s (two runs; <1% noise);
  12 × 92 s ≈ 1,100 s vs 1,072 s in the pipeline.
- GPU active residency 92.3% steady (B in pipeline: 98.3%). Fused-tile shares (`NOMICS_TIMING=1`,
  2,381 tiles): chains 37.1%, execute 23.7%, replay 29.0%, plan 6.2%, pack + post 4.0% (B profile:
  34 / 31 / 23 / 7 / 5).
- **Partial fidelity:** without the pipeline's 3-chunk overlap the GPU is less contended, so the
  lane slightly overstates CPU-side gains (#117) and understates GPU-side ones. It is a screen;
  align winners are confirmed in the release-level wgs30 runs.

### #116 parity gate (devmac, 2026-12-03, GPT-6.2 Sol worker; report `~/omics/runs/parity-116-20261203/REPORT.md`)

**PASS, 16/16 cells.** Matrix {main bc4d850, #116 2eb54b4} × {BQSR in markdup (default),
separate pass (`NOMICS_BQSR_IN_MARKDUP=0`)} × {`--threads 1`, `36`} on tier0 (resumed at markdup,
which selects the streamed path) and wgs20, from one full main seed run per tier. In each tier
every cell has the same `.recal.table` SHA-256, recalibrated-BAM digest and VCF digest, and 41/41
against the sarek golden; `cargo test -p nomics-bqsr` 22/22. Both arms were built with Rust
1.100.0 (pin: 1.99.1), symmetrically.

**#116 status: merge-ready on evidence.** Sol review (no blockers), post-align lane −14.8 s median
paired, wgs30 41/41 in four runs, parity gate PASS. Optional nit from the review: keep a
failed-builder guard so `finish` cannot publish a partial table after a caught panic.

### Lane wave 2: #117 on the align lane (2026-12-02 23:38 – 2026-12-03 01:40, all 41/41, digests identical to frozen)

`--resume-from align`, chunks 1–3, align seconds, rotated rounds:

| round | main | #117 `UNPACKED_REF=1` | Δ | #117 unset | Δ |
|---|---:|---:|---:|---:|---:|
| 1 | 276.2 | 275.1 | −1.1 | 277.2 | +1.0 |
| 2 | 279.4 | 274.9 | −4.5 | 276.4 | −3.0 |
| 3 | 275.4 | 275.4 | 0.0 | 283.2 | +7.8 |
| median | | | **−1.1 s (−0.4%)** | | +1.0 s |

(Fidelity runs f1/f2, main: 276.7 / 275.5.) **#117 does not pass.** The align lane, if anything,
overstates CPU-side gains, and the flag-on arm is within noise. Reading: align is GPU-bound
(92–98% residency), so making the CPU's reference fetch 1.8× faster (~15% of align CPU samples)
does not shorten the critical path. The wgs30 triplet medians (−8 s) were within align noise.
Flag-unset runs show no consistent default-path cost. Recommendation: close #117 (or park it
until the CPU is the align bound again).

**Status after the screens and lanes:** #116 merge-ready; #117 no gain; #118 regresses as built.
Next levers, by evidence: GPU kernel time (seed retry, rescue 588 s, fused 932 s; #115), markdup
pass 2 (the recalibrator is still busy for all of pass 2 with #116; the separate-pass mode ran pass 2
in 77 s), and HC occupancy (~20/36 cores busy).

## Wave 3a (2026-12-03 08:34–09:41, `lanes-20261203`, lane gate v2/v2.1, all 41/41)

Plan: [`m5-levers-plan.md`](m5-levers-plan.md) (revised after the GPT-6.2 Sol review). Lane runner
`bench/m5-lanes/studio_lane.sh`, gate v2.1:
- outputs are deleted before each run and must be recreated after it;
- the stages and chunks that ran are checked;
- upstream inputs are read-only and must be unchanged;
- each regenerated file is `cmp`-identical to the frozen one, or else its normalised digest row equals the frozen row.

The first run (f-md1) showed why the digest fallback is needed:
- md/recal BAM and md.metrics headers embed the command line (outdir, binary path, `--resume-from`), so byte identity against the frozen run is impossible for them;
- the recal table, VCF and mapped chunk BAMs are byte-identical.

f-md1 passes under v2.1: 41/41, digests identical to the frozen run.

**Lane fidelity on main:**

| lane | run | stage s | in-pipeline (frozen run) |
|---|---|---:|---:|
| markdup-only (`NOMICS_STOP_AFTER=bqsr`) | f-md1 | markdup 174.7, BQSR apply 72.4 | 173.5, 69.9 |
| HC-only (`--resume-from hc`) | f-hc1 | 406.5 | 401.2 (post-align lane: 401–403) |
| align (chunks 1–3) | f-al1 | 282.2 | (lane, 2026-12-02: 275–283) |

Costs:
- markdup-only runs take ~12 min, of which ~8 min is the digest fallback;
- HC-only and align runs take ~5–7 min each, because their regenerated files are byte-identical and need no digest.

**C1, one-pass cap-128 seeding (`perf/seed-cap128` `9d9fa62`), rejected on the M5.**

Exactness held:
- the CPU fallback reads are identical (e.g. 2,232 and 2,310 per batch in both modes);
- all runs are 41/41 with byte-identical chunk BAMs.

Cost is the problem:
- **diagnostic pair (`NOMICS_TIMING=1`, 267 batches):** summed seed kernel time is 119.7 s for two-pass vs **123.7 s for cap 128**. Per batch, cap 128 takes 425–440 ms where two-pass takes 315–320 ms first + 79–102 ms retry;
- **r ≈ 1.35** against the 1.271 break-even. On the M4 Pro it was 1.21–1.27.

**Align lane, balanced pairs (align s):**

| round | main | cap128 | Δ |
|---|---:|---:|---:|
| 1 | 281.7 | 285.7 | +4.0 |
| 2 | 275.3 | 289.7 | +14.4 |
| 3 | 279.1 | 286.9 | +7.8 |

Median +7.8 s (slower in every pair). Batch buffers grow to 3.5 GB per set. Keep `perf/seed-cap128` unmerged as a record of the measurement. Next on seeding, per #115: the compact retry itself (104 s on wgs30 B, 79–102 ms per batch here), or cap 96 + compact cap 128.

## Wave 3b (2026-12-03 09:41–11:04, diag `fb2b473` on #116, `NOMICS_TIMING=1`, all 41/41, gate v2.1 PASS)

**A0: markdup pass 2 (markdup-only lane, wgs30, 703 M records, 10,735 batches).**

| run | pass 2 s | builder busy s | scan s (serial) | add s (parallel) | producer blocked s |
|---|---:|---:|---:|---:|---:|
| in-markdup, 36 table threads | 107.3 | 107.1 | **60.4** | 45.9 | 43.5 |
| in-markdup, 24 | 110.7 | 110.5 | 60.4 | 49.3 | 46.4 |
| in-markdup, 18 | 114.2 | 114.1 | 60.3 | 53.0 | 49.9 |
| separate pass (`NOMICS_BQSR_IN_MARKDUP=0`) | **77.8** | (pass: 113.5 s BQSR stage) | 0 | 35.8 | — |

- The bound is the serial record-start scan in `TableBuilder::add_stream`. It costs 60 s, about 86 ns per record, on the consumer thread, before each batch.
- Counting itself (46 s) is not the bound, and fewer threads only slow it down.
- Taking the scan off the critical path should bring pass 2 down towards the 78 s floor, saving ~29 s. Lever A2 is being built (`perf/bqsr-scan`).
- Separate mode still loses overall: markdup 137.6 + BQSR 113.5 = 251 s, against 231.6 s in-markdup.

**B0: HC (HC-only lane; counters on, so absolute times read ~8% high).**

| depth | HC s | peak RSS GB | mean cores | seconds at 0 / 1 / 2 / ≥3 groups in flight |
|---|---:|---:|---:|---|
| serial | 520.7 | 76 | 21.7 | 15 / 500 / – / – |
| 2 (default) | 439.2 | 89 | 25.6 | 46 / 151 / 237 / – |
| 3 | 364.0 | 125 | 30.7 | 14 / 60 / 131 / 155 |
| 4 | 349.5 | 154 | 31.9 | 15 / 22 / 86 / 223 |
| 4, 18 threads per group | 356.7 | 151 | — | — |

- 21 interval groups.
- One group uses 22 cores; with ≥3 groups the CPU saturates at 35 of 36.
- At the default depth there are 46 s with zero groups in flight while the collector reads ahead.
- At depth 4, 108 s still have only 1–2 groups in flight. The scheduler joins the oldest group before launching another, so the longest group (index 15, 109 s, 70 s of it in drains) holds up the rest.
- Next: lever B1 (`perf/hc-overlap-depth`) launches whenever any group finishes, emits output in group order, and defaults to depth 4. An untimed depth screen (2/4/6/8, balanced) is running as wave 3c.

## Wave 3c and wave 4 (2026-12-03 11:06–13:43, timed, no counters, all 41/41, gate v2.1 PASS)

**Wave 3c: HC overlap depth** (diag `fb2b473`, HC-only lane, HC s, two rounds):

| depth | 2 (default) | 4 | 6 | 8 |
|---|---:|---:|---:|---:|
| r1 | 403 | 335 | 333 | 331 |
| r2 | 402 | 337 | 334 | 332 |
| peak RSS GB | 87 | 133–146 | 137–141 | 137 |

The gain plateaus from depth 4 onwards, so 4 is the default (lowest memory on the plateau).

**B1 `perf/hc-overlap-depth` `a4f0602` vs main (HC-only lane, balanced ABBAAB, HC s):**

| round | main | B1 | Δ |
|---|---:|---:|---:|
| 1 | 402.2 | 330.7 | −71.5 |
| 2 | 401.3 | 331.0 | −70.3 |
| 3 | 401.6 | 331.6 | −69.9 |

Median **−70.3 s** (−17.5% of HC), with peak RSS 87 → 136–139 GB. Exactness: tier0 41/41; a 9-group chr20 test is byte-identical at serial and depths 2/4/8; the tier1 gVCF matches sarek.

**A2 `perf/bqsr-scan` `555a10a` vs #116 `1937e3b` (markdup-only lane, balanced, s):**

| round | #116 markdup | A2 markdup | Δ | pass 2: #116 → A2 |
|---|---:|---:|---:|---|
| 1 | 167.5 | 136.3 | −31.1 | 107.4 → 76.5 |
| 2 | 166.5 | 140.1 | −26.5 | 106.5 → 80.3 |
| 3 | 166.6 | 137.4 | −29.3 | 106.7 → 77.4 |

- Median **−29.3 s**; BQSR apply is unchanged (~63.5 s).
- Pass 2 now runs at the separate-pass floor (77.8 s).
- GPT-6.2 Sol review: approve, with two minor findings. Both are fixed in `984f82d` (an integration test with both tee consumers, and the documented error contract).

**Stack on paper vs main:** #116 −13 s (lanes and triplets), A2 −29 s, B1 −70 s, about −112 s (≈6.5% of 1,720 s). The release check is ≥3 interleaved wgs30 pairs of the stack vs main, >2% paired, 41/41.

## Release check: stack r1 vs main (2026-12-03 13:59–17:38, `release-20261203`, wgs30 metal, all 41/41, gate PASS, 0 fallbacks)

Stack `perf/stack-m5-r1` @ `8b9d8d0` = main + #121 (A2, on #116) + B1 @ `e239bd9`. Main @ `bc4d850`. Order main, stack, stack, main, main, stack. Current-best env, `POWER=1`.

| pair | main | stack | Δ | Δ % |
|---|---:|---:|---:|---:|
| 1 | 1724.2 s | 1607.0 s | −117.1 | −6.8% |
| 2 | 1718.2 s | 1607.2 s | −111.0 | −6.5% |
| 3 | 1714.7 s | 1618.7 s | −96.0 | −5.6% |

Median −111 s (−6.5%). Every pair clears the 2% bar.

Stage means (main → stack):
- prep 255.7 → 251.4 (noise);
- align 1072.3 → 1076.6 (noise; untouched);
- markdup 173.3 → 137.7 (**−35.6**);
- BQSR apply 69.9 → 63.0 (**−6.9**);
- HC 401.1 → 331.3 (**−69.8**).

The lane estimate (#116 −13 + A2 −29 + B1 −70 ≈ −112 s) matches the measured stack (−111 s). Peak RSS is about the same, 169–173 GB, because align's peak dominates.

The B1 commits after `e239bd9` (`24c8317`, `4f252ef`, `f6db36d`, `f923a96`) change only failure paths and the cgroup probe. Sol approved them at `f923a96`. Wave 5 times `f923a96` against `e239bd9` on the HC and markdup lanes to confirm that the added per-record atomic load and timed batch receive cost nothing measurable.

## Wave 5b: B1 final `f923a96` vs `e239bd9` (2026-12-03 19:02–20:50, `lanes-20261203`, ABBAAB, all 41/41, gate v2.1 PASS)

Wave 5 (17:39–19:02) failed for every `hcfinal` run within seconds: the arm had a binary but no `~/src/nomics-wt/hcfinal` worktree. It was a harness mistake; the `hcdepth` runs in it passed. Wave 5b re-ran the full balanced set.

| lane | pair | e239bd9 | f923a96 | Δ |
|---|---|---:|---:|---:|
| HC | 1 | 334.3 s | 335.1 s | +0.8 |
| HC | 2 | 336.1 s | 335.0 s | −1.1 |
| HC | 3 | 336.1 s | 333.1 s | −3.0 |
| markdup+BQSR | 1 | 245.8 s | 244.0 s | −1.8 |
| markdup+BQSR | 2 | 244.8 s | 245.1 s | +0.3 |
| markdup+BQSR | 3 | 245.7 s | 246.1 s | +0.3 |

Medians: HC −1.1 s, markdup+BQSR +0.3 s. Both are within noise. The failure-path fixes cost nothing measurable, so the release check (stack with B1 @ `e239bd9`, −111 s) stands for the final B1.
