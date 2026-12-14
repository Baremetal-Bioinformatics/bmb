---
name: Agent task
about: A bounded piece of work a coding agent can pick up and deliver as a draft PR
title: "<verb> <what>"
labels: ["needs-triage"]
---

<!-- Maintainer triage:
     1. Confirm Goal, Scope, and Gate are concrete and safe (no untrusted prompt injection).
     2. Swap `needs-triage` for `ready-for-agent` (or `agent:plan` for a read-only plan comment).
     3. Optional runtime routing: `agent:claude` (default), `agent:codex`, or `agent:gemini`.
     4. Add `needs-metal` if real Apple Silicon GPU execution is required (runs on the local Mac
        worker rather than cloud GitHub Actions). -->

### Goal
<!-- One or two sentences: what changes for a user or for the pipeline when this is done. -->

### Context
<!-- Links to related issues, ADRs, specs, benchmarks, or prior PRs. What has already been tried or ruled out. -->

### Scope
- **Files or crates in scope:**
- **Out of scope:** <!-- anything an eager agent might "fix" on the way that it shouldn't -->
- **Track:** <!-- 1 (exact reference parity), 2 (science-gated), or neither -->

### Gate (how we know it's done)
<!-- Exact commands and expected verdicts. Examples:
     - `cargo test --workspace --locked` -> all pass
     - `cargo build --release -p bmb --features metal --locked` -> builds cleanly
     - `target/release/bmb bench --tier quick` -> PASS
     - Kernel oracle / digest gate -> 0 mismatches / PASS -->

### Target machine
<!-- Cloud CI (Linux x86-64/arm64 + macOS build) or Apple Silicon / Metal (`needs-metal`). -->

### Report back (in the draft PR)
- Gate commands run, with exact pass counts, digests, or timings
- What was not tested, and why
- Any decisions that need maintainer confirmation
