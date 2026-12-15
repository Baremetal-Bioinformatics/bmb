# Agent Software Factory

`Baremetal-Bioinformatics/bmb` is set up so coding agents (**Claude Code**, **OpenAI Codex**, and **Google Gemini CLI**) can pick up well-scoped GitHub issues, implement changes against the repository rules in [AGENTS.md](../AGENTS.md), verify gates, and open **draft pull requests** for maintainer review.

## Two execution lanes

Because GitHub's hosted `macos-15` runners can compile `--features metal` (`xcrun metal`) without exposing a real Apple Silicon GPU for compute execution, work is split into two lanes:

| Lane | Handles | Trigger | Runner |
|---|---|---|---|
| **Cloud lane** (`.github/workflows/agent-factory.yml`) | Portable Rust crates, CLI, docs, CPU tests, Metal *compile* checks, and read-only issue planning | Maintainer applies `agent:plan` or `ready-for-agent` (without `needs-metal`) | GitHub-hosted `ubuntu-24.04` |
| **Local Metal lane** (`scripts/agent_factory_local.py`) | Real **Apple Silicon / Metal** GPU kernels, `bmb bench --tier quick`, tier0 digest gates, and large local fixtures | Maintainer applies `ready-for-agent` + `needs-metal` | Pull-based worker on a maintainer's Mac |

> **Why a local pull-based worker instead of a public self-hosted Actions runner?**
> Attaching a self-hosted GitHub Actions runner to a public repository allows untrusted external PRs or workflows to execute code on your hardware. Running `scripts/agent_factory_local.py` locally pulls *only* open issues explicitly labeled by an allowed maintainer, keeping your Mac isolated from untrusted repository events.

## Label vocabulary and state machine

Create the label set once with `scripts/setup_factory_labels.sh`:

| Label | Role |
|---|---|
| `needs-triage` | Default on new issues; no agent runs automatically |
| `needs-info` | Waiting on the issue author for clarification |
| `agent:plan` | Triggers a read-only plan comment (files, approach, gate commands) |
| `ready-for-agent` | Maintainer-approved task contract ready for autonomous implementation |
| `ready-for-human` | Requires human design or implementation |
| `needs-metal` | Requires real Apple Silicon / Metal GPU execution (routed to local Mac worker; skipped by cloud lane) |
| `agent:claude` | Route to Claude Code (default if no `agent:*` label is set) |
| `agent:codex` | Route to OpenAI Codex |
| `agent:gemini` | Route to Gemini CLI |
| `agent:running` | Claimed by a cloud job or local worker (prevents duplicate runs) |
| `agent:review` | Draft PR opened and ready for maintainer review |
| `needs-human` | Agent could not finish cleanly or hit a failing gate; see issue comment |
| `wontfix` | Will not be actioned |

### Typical flow

1. An issue opens with `needs-triage` (using the **Agent task**, **Bug report**, or **Feature request** template).
2. *(Optional)* A maintainer inspects the issue text and applies `agent:plan` (plus `agent:codex` or `agent:gemini` if desired). The cloud workflow posts a concrete plan and removes `agent:plan`.
3. Once Goal, Scope, and Gate are clear and vetted, a maintainer swaps `needs-triage` for `ready-for-agent` (and adds `agent:claude` / `agent:codex` / `agent:gemini`, plus `needs-metal` for GPU work).
4. The workflow or local worker verifies:
   - the labeler has `admin` or `write` permission on the repository, and
   - the issue has zero open native blockers (`issue_dependencies_summary.blocked_by == 0`).
5. It swaps `ready-for-agent` → `agent:running`, works on branch `agent/issue-<N>-<provider>`, runs the build/test gates, pushes the branch, opens a **draft PR** with `Closes #<N>` and gate output, and swaps `agent:running` → `agent:review`.
6. Standard CI (`.github/workflows/ci.yml`) runs on `ubuntu-24.04`, `ubuntu-24.04-arm`, and `macos-15` (`--features metal` build). A maintainer reviews the diff and gate output and merges.

## Security model (public repository)

- **No auto-run on untrusted events:** `issues: [opened]` and public `issue_comment` events never invoke an agent.
- **Maintainer permission gate:** Every cloud run checks `repos/{owner}/{repo}/collaborators/{sender}/permission` and aborts unless the labeler has `admin` or `write` permission. Before applying `ready-for-agent` or `agent:plan` to a community issue, inspect the title, body, and comments for prompt injection.
- **No raw shell interpolation of issue text:** Issue title/body/comments are fetched via `gh issue view` into a file rather than interpolated into bash scripts via `${{ github.event.issue.body }}`.
- **Draft PRs only, least privilege:** Agents never push to `main` and never auto-merge. Only the single API secret needed for the chosen provider is passed to that provider's job.

## One-time repository setup

1. **Create labels:**
   ```bash
   scripts/setup_factory_labels.sh Baremetal-Bioinformatics/bmb
   ```
2. **Configure provider credentials** in GitHub (**Settings → Secrets and variables → Actions**):
   - **Claude (`agent:claude` / default):** Preferred — secretless OIDC via repository **Variables**:
     `ANTHROPIC_FEDERATION_RULE_ID`, `ANTHROPIC_ORGANIZATION_ID`, `ANTHROPIC_SERVICE_ACCOUNT_ID`,
     and `ANTHROPIC_WORKSPACE_ID` (fallback: `ANTHROPIC_API_KEY` secret).
   - **Codex (`agent:codex`):** Preferred — secretless OIDC via repository **Variables**:
     `OPENAI_IDENTITY_PROVIDER_ID`, `OPENAI_SERVICE_ACCOUNT_ID`, and `OPENAI_OIDC_AUDIENCE`
     (fallback: `OPENAI_API_KEY` secret).
   - **Gemini (`agent:gemini`):** Preferred — secretless GCP Workload Identity Federation +
     Vertex AI via repository **Variables**: `GCP_PROJECT_ID`, `GCP_LOCATION`,
     `GCP_WORKLOAD_IDENTITY_PROVIDER`, and `GCP_SERVICE_ACCOUNT` (fallback: `GEMINI_API_KEY`
     secret).
3. **Enable PR creation for GitHub Actions** in **Settings → Actions → General → Workflow permissions**:
   - Check **Allow GitHub Actions to create and approve pull requests**.
4. **Branch protection on `main`:**
   - Require pull requests before merging (no direct pushes or force-pushes).
   - Require status checks from `.github/workflows/ci.yml`: `test (ubuntu-24.04)`, `test (ubuntu-24.04-arm)`, `test (macos-15)`.
   - Require at least one human approval before merging draft/ready PRs.

## Running the local Apple Silicon / Metal worker

On your Mac (with `gh` authenticated and whichever local CLIs you use — `claude`, `codex`, and/or `gemini` — installed on `PATH`):

```bash
# Dry-run: list eligible unblocked Metal issues without claiming them
python3 scripts/agent_factory_local.py --repo Baremetal-Bioinformatics/bmb --require-label needs-metal --dry-run

# Process one eligible issue in an isolated git worktree under lockf
python3 scripts/agent_factory_local.py --repo Baremetal-Bioinformatics/bmb --require-label needs-metal --once

# Run a specific issue with a chosen backend
python3 scripts/agent_factory_local.py --repo Baremetal-Bioinformatics/bmb --issue 42 --agent gemini --once

# Poll continuously (every 5 minutes)
python3 scripts/agent_factory_local.py --repo Baremetal-Bioinformatics/bmb --require-label needs-metal --poll-seconds 300
```

For local Google tasks with Antigravity, set
`BMB_GEMINI_CMD="agy --mode accept-edits --disable-slash-commands -p"`.
The worker appends the prompt as one argument. Headless sessions need permission for
any commands they run. The cloud workflow keeps its own CLI configuration.

By default the local worker:
- verifies the issue was labeled by a repository `admin`/`write` maintainer,
- skips issues that are assigned or have open `blocked_by` dependencies,
- checks out an isolated worktree off `origin/main`,
- runs the local workspace and Apple Silicon / Metal GPU gates serially under `lockf -k /tmp/bmb-heavy.lock`:
  1. `cargo build --release -p bmb --features metal --locked` (build the worktree CLI before the BAM statistics fixtures),
  2. `cargo test --workspace --locked` (requires non-zero passing tests and zero failures),
  3. `cargo test -p bmb-gpu --features metal --locked` (requires Metal GPU tests including `gpu_sums_host_buffer_in_place` and `tickets_match_synchronous_results`),
  4. `cargo test -p bmb-align --features metal --locked` (requires the `tests/ksw_align2_gpu.rs` GPU suite),
  5. `cargo test -p bmb-dv --features metal --locked -- --ignored gpu_bootstrap_repairs_long_fragments_and_reuses_model gpu_wave31_pair_mapq gpu_k51_recovers_copy_42` (requires all 3 ignored GPU tests to pass),
  6. `target/release/bmb doctor --json --bench-mib 64` (verifies `host.gpu_backend == "metal"`, a detected GPU device, no GPU error/skip, and finite positive `checks.micro_bench.gpu_sum_gib_s` bandwidth so silent CPU fallback is rejected), and
  7. `target/release/bmb bench --tier quick` (requires both a `bmb bench: PASS` verdict and a `metal` backend),
- rejects zero-test matches, failed GPU tests, or CPU-only `bmb doctor --json` output by marking the issue `needs-human` instead of opening a draft PR, and
- opens a **draft PR** with the exact gate outputs (pass counts, `bmb doctor` GPU backend/bandwidth summary, and `bmb bench: PASS` line). Pass `--no-metal-gate` to skip the Metal-specific checks and run only `cargo test --workspace --locked`.
