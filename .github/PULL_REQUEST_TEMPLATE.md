### Summary
<!-- One or two sentences describing what changed and why. -->

Closes #

### Execution track
- [ ] Track 1 (exact reference parity)
- [ ] Track 2 (science-gated native pipeline)
- [ ] Docs / CI / tooling (no pipeline output changes)

### Gates & evidence
<!-- List the exact commands run and their observed verdicts (pass counts, digests, timings). -->
- `cargo test --workspace --locked`:
- `cargo build --release -p bmb --features metal --locked` (if applicable):
- `target/release/bmb bench --tier quick` (if applicable):
- Additional gates (tier0 digests / kernel oracle / GIAB):

### What was not tested
<!-- Call out any hardware or fixture gate not run here (e.g., CUDA / large fixtures). -->

### Checklist
- [ ] Did not run `cargo fmt`
- [ ] No new bioinformatics or compression dependencies
- [ ] Any `unsafe` is confined to `bmb-mem`, `bmb-gpu`, or `bmb-simd` (with matching portable twin for NEON)
- [ ] Docs and CLI flags pass `cargo test -p bmb`
