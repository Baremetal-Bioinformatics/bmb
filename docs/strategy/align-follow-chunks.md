# Following spilled prep chunks

## Problem and scope

On main `1f290d79dfe65bafce588304e20491a3fe9b497a`, the supplied gate-machine
measurement (20 cores + GPU, HCC1395 exome pair from FASTQ, `NOMICS_TIMING=1`)
shows normal prep taking 54.5 s for 85.7M pairs. Alignment initially sustains
264k reads/s and 0.3 batches in flight for about 45 s, then 1,005k reads/s
and 2.6 batches in flight; CPU use in the first minute is 9–25%. Tumour prep
takes 71.3 s for 101.8M pairs, with the same shortage for about 65 s. Estimated
lost alignment capacity is about 80 s of a 1,055 s run. These are supplied
baseline measurements, not measurements of this change.

Prep deals to twelve files round-robin. Following only the first file limits
the aligner's input rate until prep finishes.

## Scheduling

Only overlapped spilled BAM-direct runs opt in. `DEFAULT_FOLLOW_CHUNKS=4`
for `--wes`; without `--wes` the default is 1. `NOMICS_FOLLOW_CHUNKS` overrides
this, clamped to 1..=12 (invalid/unset uses the default). An exome run without
`--wes` can explicitly set `NOMICS_FOLLOW_CHUNKS=4`. The number of in-flight
alignment jobs, `SEEDED_QUEUE`, and production `-K 100000000` are unchanged.

Each admitted chunk has one blocking reader worker and a request/response
rendezvous. It can hold at most one partial or ready raw batch. The scheduler
tries admitted chunks in ascending order, sending the earliest available
complete batch through the existing seeder. It requests that chunk's next
batch only after handing this one over. If none is ready and outstanding
jobs are below the usual in-flight target, it admits the next chunk, subject
to the window limit. Admission counts chunks until their output is delivered
to the sorter, not merely until their input reaches EOF. A completed later
chunk cannot free a slot ahead of an earlier chunk.

`FollowReader` moved unchanged into nomics-align so the slow-writer regression
uses the production reader. Temporary EOF, even halfway through a FASTQ
line or between mates, still blocks the same parser. There is no partial
batch submission. In-memory prep, prep overlap disabled, resume-align,
SAM-text, and limit 1 retain the sequential reader path.

## State audit

Reference anchors: bwa v0.7.19 [fastmap.c `process`](https://github.com/lh3/bwa/blob/v0.7.19/fastmap.c),
[bwamem.c `mem_process_seqs` and `worker2`](https://github.com/lh3/bwa/blob/v0.7.19/bwamem.c),
and [bwamem_pair.c `mem_pestat`, `mem_pair`, `mem_sam_pe`](https://github.com/lh3/bwa/blob/v0.7.19/bwamem_pair.c).
The detailed port audit is in `docs/spec/bwa.md`, sections 0.4, 1, 6 and 7.

- Input/parser state: each chunk owns its two streams, FASTQ line scratch,
  reads and base count. The unchanged `read_batch_limited` uses the production
  unlimited-pair setting and the same fixed base threshold, including the
  threshold-crossing pair. Waiting never commits a short batch.
- Batch position: each reader owns its `BatchCutter`, including skipped batch
  count, first-pair count and ordinal. These reset per chunk. The consumer's
  `PairCursor` also remains per chunk. `first_pair + p` is the same input to
  the pair/read hash tie-breaks as before; no process-global RNG is introduced.
- Alignment: `process_batch_seeded_to` creates regions, per-block `AlignAux`,
  pestat, rescue plans/results and output slots afresh for each batch. Pestat
  uses that entire batch only; it is not a running insert-size estimate.
  Blocks are concatenated in their original order. RG and immutable index/
  scoring options come from the same chunk and index as before.
- Seeder and GPU scratch: one seeder still serializes seeding. Seed-buffer,
  rescue, fused and two-pass engine pools cross batches, but contain scratch
  allocations, not persistent alignment decisions. Jobs initialize their
  used inputs/lengths; output lookup uses the current batch's read indexes.
  Seed-table cache identity remains index-specific. CPU fallback and selected
  mode settings are unchanged. CPU worker-pool `GEN_SCRATCH` and
  `MERGE_SCRATCH` likewise clear/refill used vectors for each call; persistent
  worker identity does not select tie-breaks. CUDA scheduling parity still
  requires its gates.
- Process-wide timing epoch, seed-set/fallback counters, warning-once flags,
  seed-verification batch counter, extension statistics and diagnostic batch
  registry can observe another schedule. They affect diagnostics, not records.
  Diagnostic chunk/ordinal/RG context is set on each batch job as before.
- `BatchOutput<Vec<u8>>` appends each batch's bytes in order. `BamRecords`
  finishes into per-reference `BinnedRecords`; `ChunkRecords::absorb` assigns
  its batch index in absorption order. Global FIFO job joining is retained,
  which preserves each chunk's FIFO subsequence even when chunks interleave.
  `sort_chunk_into` ties on `(key, bin, record, batch, offset)`, so stable
  equal-coordinate ordering and emitted BAM/BGZF bytes are unchanged.
- Counts and pestat logs accumulate separately by chunk. Headers are indexed
  by chunk and taken once. Completion now requires that chunk's EOF flag AND
  zero outstanding jobs (including the seeder/seed queue), in increasing chunk
  order. The old single read-through watermark/front-job assumption would be
  invalid for interleaved input; it has been replaced explicitly.
- The consumer drains finished FIFO jobs on input timeouts to release window
  slots even when the reader cannot admit another chunk. A drop guard cancels
  window waits on errors or unwinding. Sorter callbacks,
  `written`, `aligned`, spill reaper marks and `align chunk NNNN` lines still
  occur exactly once, in chunk order, after all batches finish and sorting/
  writing succeeds. The BAM writer's last-chunk budget, markdup preparation,
  and manifest vectors therefore see the same order. No markdup logic changed.

## Memory bound derived from storage

This is a chunk-count bound, not a fixed RSS promise. For a particular input,
let `B[c,b,t]` be BAM bytes (including record length prefixes), and `N[c,b,t]`
be the record count for chunk c, batch b, reference bin t. `BamRecords::into_bins`
allocates exactly:

```
U[c] = sum over b,t with records: round_up_to_page(B[c,b,t] + 8*N[c,b,t])
```

This includes the eight-byte sort key for every record and per-bin page
padding. Chunk metadata additionally holds a PageBuf descriptor per batch,
a Vec per reference, and `(batch, BinSpan)` entries per populated bin, with
normal Vec capacities. `ChunkRecords::held` reports U, excluding that metadata.
The scheduler introduces no second full copy of these records.

At limit L, at most L chunks are admitted but not yet handed to the sorter.
Thus **exome default L=4 can retain up to three additional full chunks**:
`3*max(U[c] + chunk_metadata[c])`, plus **three additional raw batches** and
four reader thread stacks/channel bookkeeping. This is a conservative upper
bound relative to the sequential reader; chunks may hold far less in practice.
A raw batch's heap is `capacity(reads)*size_of(Read)` plus the sum of each read's
name/sequence/quality capacities and the parser line buffer. There is still
only one seeder, one seeded queue slot, and the original alignment job limit.
The twelve pairs of 4 MiB BufReaders were already allocated before alignment.
Sorter backlog remains the existing separate queue; this is not a new bound
on its memory or on total process RSS.

There is no honest universal exome GiB number from pair count alone: read
names/lengths, CIGAR/tags, supplementary records, bin occupancy and batch count
are data-dependent and are not capped by `--wes`. The formula above is the
worst-case additional retention for the actual input, rather than assuming
that a compressed BAM size equals its mapped in-memory size. Gate-machine
`NOMICS_TIMING` reports chunk mapping allocations to instantiate the bound.

**30x genome default L=1: zero additional chunk buffers, raw batches or reader
workers.** With an explicit override of four, three 21 GB chunks alone would
add about 63 GB before sort keys, padding, raw batches and metadata. That
cannot be shown safe on a 121 GB host with an existing ~80 GB peak, so it is
not the whole-genome default. Exome selection is explicit, not inferred from
compressed FASTQ size.

## Validation

The small portable CPU regression uses real files growing in round-robin
113-byte steps, including partial lines and mates. It uses the existing
limited-pair cutter to make three small batches per chunk, with unequal
chunk sizes and stable-sort ties. It compares full BAM file bytes and pestat
logs against the sequential path for limits 1, 2 and 4, through both sorter
outputs. It checks per-chunk first-pair IDs/ordinals and callback order, and
holds prep open until exactly the window's chunks have submitted alignment batches.
Five chunks exercise retirement beyond the four-chunk window. Separate tests
cover empty chunks, reader errors and output callback errors.

CUDA parity, HCC1395 whole-pair gates, measured throughput/occupancy and
full-exome RSS remain gate-machine work. No performance improvement is claimed
from the Mac tests. See the PR for exact commands and results.

Mac validation (Rust 1.99.1, portable CPU; every build/test/gate command was
wrapped in `lockf -k /tmp/nomics-heavy.lock`):

- `cargo test -p nomics-align -p nomics`: passed the default suite, including
  92 CLI unit tests, 35 alignment unit tests at that point, CLI integration
  fixtures and alignment C-oracle tests. Seven tests were ignored by their
  existing annotations (opt-in fixtures/platform-specific checks).
- Final `cargo test -p nomics-align --lib`: 36 passed, 3 ignored; includes
  both new regressions. Final `cargo test -p nomics --bin nomics`: 92 passed,
  1 ignored. No rustfmt command was run.
- `scripts/mac_tier0.sh cpu /tmp/nomics-follow-tier0-final-normal`: 41/41
  digest gates passed.
- `RUN_EXTRA='--spill-prep --wes --save-mapped true' scripts/mac_tier0.sh cpu
  /tmp/nomics-follow-tier0-final-spill`: 41/41 digest gates passed; log confirms
  a four-chunk limit and callbacks 0001 through 0012 in order.
- Both gates set `NOMICS_BUILD_DIR="$PWD/target"` and `NOMICS_RG_DS` to the reference
  FASTA path the goldens record in their read-group DS field.
  All twelve mapped BAM files also match byte-for-byte between the two modes.

During development an error-callback regression hung; it identified the missing
cancellation signal, now fixed and covered. A test initially observed worker
start order, which is intentionally nondeterministic; it now observes ordered
submission and separately verifies final bytes. One initial spill gate invocation
omitted the required boolean value for `--save-mapped` and exited at argument
parsing; the corrected invocation above passed. Existing `nomics-hc` deprecated
`fetch_update` warnings were left unchanged. No CUDA, full HCC1395 pair, full
30x genome, or gate-machine throughput/RSS run was attempted on this Mac.

## Gate machine results (2026-11-17)

CUDA build, 20 threads, cold page cache before each run. HCC1395 exome pair from
FASTQ (`--wes --spill-prep`) through the full gate: in every run all 24 chunk BAMs,
both samples' markdup and recalibration boundaries and the 16 chain comparisons
pass. Times in seconds.

| | main `1f290d7` | four chunks, `c532110` | four chunks, `403cd71` | six chunks, `403cd71` |
|---|---|---|---|---|
| Normal, align stage | 246.3 | 241.9 | 213.9 | 207.3 |
| Normal, whole sample | 368.2 | 363.5 | 335.0 | 328.6 |
| Tumour, align stage | 299.1 | 271.0 | 260.3 | 256.6 |
| Tumour, whole sample | 437.0 | 412.6 | 400.8 | 396.7 |
| Both samples | 805.2 | 776.1 | 735.8 | 725.4 |
| Peak resident memory (GiB) | 53.3 | 62.3 | 62.5 | 64.3 |

The chunk writer, not the aligner, ends the align stage. One sorter thread writes
the chunk BAMs in order, and while batches are still aligning each takes about 23 s
on its overlap budget, so it falls behind on main too: when the last batch is
aligned, five chunks are still waiting, and the last is written 35 s (normal) and
41 s (tumour) later. `c532110` aligned its last batch 18 s (normal) and about 45 s
(tumour) sooner, but the writer was no further on, so that wait grew to 48 and 57 s.
`403cd71` writes a chunk that the sorter picks up after the last batch on all
threads (about 3 s instead of 8), and the wait is 23 and 27 s. The mapped chunk
BAMs are published only because the gate compares them (`--save-mapped true`).
With four chunks the normal sample is still
short of input for about a minute: prep runs slower beside a busy aligner (69 to
71 s against 54.5 s), so four of its twelve streams supply about 0.85 million reads
a second against the 1.0 million the aligner takes. Six chunks close most of that
for about 2 GiB more peak memory. The default stays at four; `NOMICS_FOLLOW_CHUNKS=6`
is the faster setting on this machine. The default is keyed on `--wes` alone, not on the size
of the input: a deep exome holds up to three more chunks than before whatever their
size, and nothing caps that.

The Mutect2 chain that follows in the same run is not touched by this change and
varies from run to run (228, 232, 245 and 230 s in the four runs above), so the
comparison is of the two samples' preprocessing, not of the run total.

Germline exome (tier1, 18 stage gates pass in every run), `c532110`: 267.3 s with
in-memory prep; with spilled prep 267.9 and 268.9 s following one chunk, 263.9 and
267.3 s following four. Its prep takes 23 s and overlaps the index load, so there is
little to gain. Whole genomes keep one chunk and were not rerun.
