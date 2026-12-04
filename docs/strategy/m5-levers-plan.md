# M5 Ultra: plan for the next three levers (2026-12-03, revised after review)

Context: [`m5-ultra-sprint.md`](m5-ultra-sprint.md) (results, release policy, lanes) and
`m5-gpu-kernels.md` (#115, branch `design/m5-gpu-kernels`). Baseline: main `bc4d850` with the
current-best env, wgs30 1,720 s median, 41/41. #116 (measured −13 to −15 s, post-align) is ready for
review; #117 and #118 stay drafts. Peer review: GPT-6.2 Sol (2026-12-03), findings folded in below
(§ Review).

**Release target.** In ≥3 interleaved wgs30 pairs against contemporaneous main controls, the stack's
paired gain must exceed 2% (~35 s at 1,720 s, which is a planning reference only), with 41/41. #116's
measured ~13 s counts; the rest is unproven.

**Acceptance per change** (release policy, tightened):
- Before the wave, write down per lane: the metric (stage seconds from `stages.tsv`, or lane wall
  time) and the threshold.
- Run ≥3 paired reps in balanced AB/BA order and report every paired delta. Three pairs are a screen:
  three wins in the same direction still have p = 0.125 on a one-sided sign test. Add pairs when the
  result sits near the threshold or depends on order.
- Every rep must pass the lane gate (§0).
- The stage's oracle or parity gate must pass.
- GPT-6.2 Sol review before merge.

| lever | stage now (s) | evidence | what we can claim now | lane |
|---|---:|---|---|---|
| A. markdup pass 2 / BQSR table builder | markdup 167 (pass 2 ~106) | historical: separate-pass mode ran pass 2 in 77 s (before #116) | ≤ ~30 s opportunity, to be re-measured on the #116 build | markdup-only (new) |
| B. HC occupancy | 401 | 20–27 of 36 cores busy; groups independent | unknown until B0 | HC-only (new) |
| C. GPU kernels (#115) | align ~1,070 | #115 model; old-config kernel intervals | C1 ≈ 25–35 s under #115's model; C2/C3 unknown | align lane |

## 0. Lane gate and plumbing first (blocks every timing wave)

**Provenance (review blocker 1).** `studio_lane.sh` clones the frozen run, including the outputs the
resumed stage is meant to produce. A stage that silently failed to publish would leave a stale clone,
and the gate (41/41, digests equal to frozen) would still pass. Fix:
1. After cloning, delete every output the resumed stages produce, plus `stages.tsv` and timing files:
   - align: the selected chunks' BAMs;
   - markdup: md/recal BAMs and the recal table;
   - HC: VCF and gVCF.
2. After the run, require every one of them to exist again, with mtime after the lane start (in
   nanoseconds, from `stat -f %Fm`).
3. Require `stages.tsv` to list exactly the expected stages, and the log to list exactly the selected
   align chunks.
4. Fail on any digest or compare command error (no `|| true`).
5. Where the contract is byte-identity with main (BAMs, recal table, VCFs), `cmp` the regenerated file
   against the frozen file. The normalised digest alone does not prove byte identity.
6. Make the upstream inputs read-only in the clone (`chmod a-w`), so the stage cannot have changed them.

Past lanes: every lane run in waves 1–2 re-ran its stage (fresh, distinct stage times per run). The
bulk outputs were deleted on PASS, so we can't now prove every output was republished. The lanes' timing
conclusions stand. #116's exactness rests on fresh-directory wgs30 runs (triplets, 41/41) and its
parity gate, not on the lanes.

**Digest cost (review blocker 2).** Drop the plan to reuse frozen rows based on mtime or inode.
- APFS clones get new inodes, and a same-size rewrite with a preserved mtime could slip through such
  a check.
- The digest cache keys on (kind, dev, inode, size, mtime ns), so clones miss it.
- New rule: recompute every regenerated row on every rep. Reuse frozen rows only for the read-only
  upstream inputs from step 6, which are verifiably unmodified.
- To cut cost, time the existing digest per row, then try a raw `cmp` before normalised hashing for
  rows that must be byte-identical anyway.
- Any run that claims a full rehash uses `--no-cache`.

**New lanes**, each fidelity-checked once on main (±1.5 s against the in-pipeline stage):
- markdup-only: `--resume-from markdup` with `NOMICS_STOP_AFTER=bqsr` (`pipeline.rs:3056`);
- HC-only: `--resume-from hc`.

`wave.sh`: balanced AB/BA order within rounds, and rotated across rounds.

## A. Markdup pass 2: the in-markdup BQSR table builder (#116 follow-up)

**What bounds it.** With #116 the recalibrator is busy for 106.4 of pass 2's 106.6 s, and markdup blocks
on it through the tee (`mark_files_teed`, `pipeline.rs:2489`). The consumer calls `add_stream` once per
batch. `add` splits the batch into one contiguous chunk per shard and waits for all of them before
the next batch.

**A0. Measure and screen first** (diagnostic markdup-only runs on the #116 build):
- Re-measure pass 2 in both modes (in-markdup, and `NOMICS_BQSR_IN_MARKDUP=0`) on the #116 build. Count
  the separate table pass in any end-to-end comparison. This sets A's real ceiling.
- Under `NOMICS_TIMING`, record:
  - for each batch: records, wall time in `add`, mean and max busy time per chunk (imbalance), and
    the record-start scan time;
  - for **each** tee consumer: time blocked in send.
- Screen the builder's thread budget (`NOMICS_BQSR_TABLE_THREADS`, 18/24/36) before writing any
  scheduling code.

**A1. Dynamic chunking**, only if A0 shows imbalance. Split each batch into many small chunks and use
work stealing, with one exclusively owned shard per worker. The review confirmed this is exact:
- `add_base`, `merge` and `group_qual` add `u64` counts into fixed slots;
- read-group indices come from the header, covariate keys are deterministic, and the context scratch
  is rewritten per read;
- `gathered_estimates` stays `None` in shards, and floating point runs only after the merge, in a
  fixed order;
- report rows are sorted.

Keep the first error by record order and the #116 failed-batch guard. Tests:
- compare report and applied-BAM bytes across randomised chunk-to-shard assignments on a multi-group,
  multi-read-group fixture;
- a guard test that fails if a float accumulator is added to `TableShard`.

**A2. Scan overlap**, only if the scan matters. Pass record offsets from the **rewritten** batches
(the producer's input offsets come before re-encoding, `nomics-markdup/src/lib.rs:1378`).

**A3 (stretch, design only).** Markdup pass 1 (~60 s) doesn't overlap align on the spilled path
(`overlap_plan` requires `!disk`). Quantify the opportunity before writing code.

**Gates:**
- tier0 parity: {in-markdup, separate} × {--threads 1, 36}, with the recal table and recal BAM
  byte-identical to main;
- markdup-only lane per §0, and the recal table `cmp`-identical;
- Sol review.

## B. HaplotypeCaller occupancy

**Structure (confirmed by review).** 42 interval groups. Each gets its own RNG, traversal, finisher,
deletion state and gVCF block state. `Context` and the lookup tables are read-only, dbSNP uses
positional reads, and the multi-group writer runs after ordered gathering. Two groups run at a time,
each with its own 36-thread rayon pool, **plus** scoped OS threads for activity precompute. Inside
a group:
- a serial traversal dispatches active regions;
- a single in-order finisher holds the RNG;
- each downsampler draw forces a drain.

**B0. Diagnostics that work on macOS (review: the existing counters don't).** `cores=` reads Linux
`/proc/self/stat` and reports zero on macOS. The progress counters and the DRAIN/PRECOMPUTE flags are
process-global, so overlapping groups overwrite them. Add:
- per-group interval logs: collector wait, traversal, precompute, drain and finisher busy;
- host CPU use from `getrusage` / `proc_pid_rusage` sampled each second, or from `powermetrics`.

Then compare three settings on the HC-only lane: serial (`NOMICS_HC_OVERLAP=0`), today's 2, and a deeper
in-order overlap. Measure the tail left by the largest group.

**B1. Deeper overlap in collector order (first experiment).**
- Add a separate depth knob, `NOMICS_HC_OVERLAP_DEPTH`. Keep `NOMICS_HC_OVERLAP` semantics unchanged.
- Run groups in the existing order, keeping each group's input order and its output index.
- Budget the pool and precompute threads jointly across the groups in flight.
- Do **not** start with global longest-first. The collector scans forward to the requested group's
  last padded interval and buffers every untaken group along the way, so requesting a late group
  first can leave most of the BAM in memory.
- If in-order depth wins, try longest-ready scheduling within a byte-bounded lookahead. Count collector
  buffers, active inputs, prepared regions and pending output against the bound.
- Gate serial against overlapped runs on a fixture with several file-backed groups, in VCF and gVCF
  modes.

**B2. Drains (only if B0 shows they matter).**
- Traversal can't cross an unresolved draw. The RNG state after earlier QD annotations selects the
  retained reads, and those change dirty-locus activity and later region membership.
- Bounded experiments: start the drain at the exact dispatched-region frontier, and overlap
  RNG-independent work such as read decoding. If the wait comes from an early region queued behind
  later work, test dispatch priority first.
- gVCF mode has no QD handoff, so it serves as the control.
- Precondition: worker panics must reach a terminal error, the RNG-handoff hang the #118 review
  flagged.

**B3. Finisher (only if B0 shows it bounds).** Move only steps that neither draw from the RNG nor
touch output order. Map the RNG draws first.

**Gates:**
- tier0 and tier1 VCF and gVCF byte-identical;
- HC-only lane per §0;
- runs with `NOMICS_HC_OVERLAP=0` and depth 1 stay identical to main;
- Sol review.

## C. GPU kernel time (#115)

The serial-chunk align lane can misprice GPU gains in either direction. Winners are confirmed only in
the release wgs30 run.

**C1. One-pass seed at cap 128, priced early (`NOMICS_SEED_WORK=cap128`; #115 Experiment 1).**
- Implement on devmac. Exactness: `seed_gate` (zero interval differences; residual IDs equal to the
  two-pass run at stride 128); `NOMICS_SEED_VERIFY=1` tier0 41/41, packed and plain.
- Price it first with a production-shape replay on studio: wgs30 batches, with compact retry, residual
  CPU reseeds, packing and the live-buffer cost included.
- Break-even: the all-read cap-128 pass may cost ≤27% more than the cap-64 pass.
- Only after that, the align lane.

**C0. Apple10 counters** (diagnostic slot). Use a custom GPU Counters template to record isolated warm
replays of `fused_bench` (wgs30 dump), `ksw_bench` and `seed_gate`, plus a 30 s attach to a non-timed
align-lane run. Analyse on devmac. These counters decide C2/C3 and any kernel rewrite.

**C2. Fused launch geometry** (#115 Experiment 2, existing knobs). Sweep `fused_bench` on studio.
Advance only if paired gains beat the replay scatter in both kernel time and tile wall time.

**C3. Rescue threadgroup shape.** Sweep 1/2/4/8 SIMD groups per threadgroup on `ksw_bench` (both
oracles, seven-field mismatches zero).

**Gates:**
- the oracles above;
- tier0 and tier1 41/41 (Metal);
- align lane per §0, with warm-up seen and zero fallbacks;
- Sol review at `xhigh`.

## Schedule

studio runs one job at a time. Development and oracles run on devmac under `lockf
/tmp/nomics-heavy.lock`. Microbenchmarks on studio count as timed jobs.

| step | where | what | studio time |
|---|---|---|---|
| 1 | devmac | §0 gate fixes and new lanes; A0/B0 counters; C1 implementation (Sol, `xhigh`) | — |
| 2 | studio | wave 3, diagnostic: lane fidelity; A0 (both modes, thread-budget screen); B0 (serial / 2 / deeper in order); C1 production-shape pricing; C0 | ~4 h |
| 3 | devmac | candidates chosen by wave 3: A1 or A3-knob, B1, C1, each gated on devmac | — |
| 4 | studio | wave 4, timed: lanes, ≥3 balanced pairs per candidate, predeclared thresholds | ~4–5 h |
| 5 | — | Sol reviews; PRs ready for Robert | — |
| 6 | studio | release: stack vs contemporaneous main, ≥3 interleaved wgs30 pairs, >2% paired, 41/41 | ~6 h |

## Review (GPT-6.2 Sol, 2026-12-03) and what changed

| # | finding | severity | change |
|---|---|---|---|
| 1 | lane can pass on stale cloned outputs | blocker | §0 provenance: delete, recreate, assert, `cmp` |
| 2 | mtime/inode digest reuse unsound; FULL_DIGEST on first/last only is insufficient | blocker | recompute regenerated rows every rep; reuse only read-only inputs |
| 3 | global longest-first breaks the collector memory bound | major | B1 in collector order first; bounded lookahead later |
| 4 | HC `cores=` is Linux-only; flags are process-global | major | B0 per-group intervals + host CPU |
| 5 | B2 "run ahead to next draw" is infeasible | major | B2 restated as bounded experiments |
| 6 | estimates mix configurations; 20–60 and 60 s unsupported | major | table now states what is measured vs unknown |
| 7 | 3 pairs + fixed 5 s is a screen | major | predeclared thresholds, balanced order, extra pairs near threshold |
| 8 | A1 exact, with stated invariants; screen thread budget first | minor | A0 screens the budget first; invariant tests; rewritten-batch offsets |
