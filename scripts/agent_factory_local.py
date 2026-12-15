#!/usr/bin/env python3
"""Pull-based local Apple Silicon / Metal agent worker for Baremetal-Bioinformatics/bmb.

Polls open `ready-for-agent` issues (by default scoped to `needs-metal`), verifies
that the `ready-for-agent` label was applied by a repository maintainer (`admin`
or `write`), checks out an isolated git worktree off `origin/main`, runs the
selected local CLI agent (`claude`, `codex`, or `gemini`), verifies workspace and
Metal-feature GPU tests plus `bmb doctor --json` and `bmb bench --tier quick`
under a serialization lock, and opens a draft PR.

Designed so your Mac never needs to run as a public self-hosted Actions runner.
"""

from __future__ import annotations

import argparse
from collections.abc import Callable
import json
import math
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

# Reuse the canonical routing/prompt constants from the CI helper in the same dir.
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import agent_factory_ci as factory  # noqa: E402


def wrap_heavy(cmd: list[str], lock_path: str, system: str | None = None) -> list[str]:
    """Serialize heavy builds/runs so parallel local jobs do not OOM a 24 GiB Mac."""
    plat = (system or platform.system()).lower()
    if plat == "darwin":
        return ["lockf", "-k", lock_path, *cmd]
    if plat == "linux":
        return ["flock", lock_path, *cmd]
    return cmd


def latest_labeler(events: list[dict[str, Any]], label_name: str) -> str | None:
    """Return the GitHub login that most recently applied `label_name`."""
    login: str | None = None
    for ev in events:
        if ev.get("event") == "labeled" and (ev.get("label") or {}).get("name") == label_name:
            actor = (ev.get("actor") or {}).get("login")
            if actor:
                login = actor
    return login


def select_agent_for_issue(issue: dict[str, Any], override: str = "", default_agent: str = "claude") -> str | None:
    if override:
        return override
    labels = {lbl["name"] if isinstance(lbl, dict) else str(lbl) for lbl in issue.get("labels", [])}
    selected = sorted(factory.AGENT_LABELS[lbl] for lbl in labels if lbl in factory.AGENT_LABELS)
    if len(selected) > 1:
        return None
    return selected[0] if selected else default_agent


def is_issue_eligible(
    issue: dict[str, Any],
    *,
    require_label: str = "",
    allow_assigned: bool = False,
) -> tuple[bool, str]:
    if issue.get("state") != "open":
        return False, "not open"
    if issue.get("pull_request") is not None:
        return False, "is a pull request"
    labels = {lbl["name"] if isinstance(lbl, dict) else str(lbl) for lbl in issue.get("labels", [])}
    if "ready-for-agent" not in labels:
        return False, "missing ready-for-agent"
    if "agent:running" in labels or "agent:review" in labels:
        return False, "already running or in review"
    if require_label and require_label not in labels:
        return False, f"missing required label {require_label}"
    if not allow_assigned and issue.get("assignees"):
        return False, "already assigned"
    blocked_by = int((issue.get("issue_dependencies_summary") or {}).get("blocked_by") or 0)
    if blocked_by > 0:
        return False, f"blocked by {blocked_by} open issue(s)"
    selected = [factory.AGENT_LABELS[lbl] for lbl in labels if lbl in factory.AGENT_LABELS]
    if len(selected) > 1:
        return False, f"multiple agent labels: {selected}"
    return True, "eligible"


def build_agent_command(
    agent: str,
    *,
    prompt: str,
    fallback_summary: Path,
    env: dict[str, str] | None = None,
) -> list[str]:
    """Construct the local CLI invocation for Claude Code, Codex, or Gemini CLI."""
    env_map = env if env is not None else os.environ
    override_var = f"BMB_{agent.upper()}_CMD"
    if env_map.get(override_var):
        return [*shlex.split(env_map[override_var]), prompt]

    if agent == "claude":
        return ["claude", "-p", prompt, "--allowedTools", "Bash,Read,Edit,Write,Glob,Grep"]
    if agent == "codex":
        return ["codex", "exec", "--sandbox", "workspace-write", "-o", str(fallback_summary), prompt]
    if agent == "gemini":
        return ["gemini", "-p", prompt, "--approval-mode", "auto_edit"]
    raise ValueError(f"unsupported agent: {agent!r}")


def gh_json(args: list[str]) -> Any:
    proc = factory.run(["gh", *args])
    return json.loads(proc.stdout)


def verify_maintainer_labeler(repo: str, issue_number: int, allowed_labelers: set[str] | None) -> tuple[bool, str]:
    events = gh_json(["api", "--paginate", f"repos/{repo}/issues/{issue_number}/events"])
    labeler = latest_labeler(events, "ready-for-agent")
    if not labeler:
        return False, "could not find labeled event for ready-for-agent"
    if allowed_labelers is not None:
        if labeler in allowed_labelers:
            return True, f"labeled by allowlisted user @{labeler}"
        return False, f"labeler @{labeler} not in --allowed-labelers"
    perm_proc = factory.run(
        ["gh", "api", f"repos/{repo}/collaborators/{labeler}/permission", "--jq", ".permission"],
        check=False,
    )
    perm = perm_proc.stdout.strip() if perm_proc.returncode == 0 else "none"
    if perm in factory.ALLOWED_PERMISSIONS:
        return True, f"labeled by @{labeler} ({perm})"
    return False, f"labeler @{labeler} has permission {perm!r}"


ANSI_ESCAPE_RE = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
CARGO_TEST_RESULT_RE = re.compile(
    r"^test result:\s+(ok|FAILED)\.\s+(\d+)\s+passed;\s+(\d+)\s+failed;\s+(\d+)\s+ignored;\s+(\d+)\s+measured;\s+(\d+)\s+filtered out",
    re.MULTILINE,
)
CARGO_TEST_CASE_OK_RE = re.compile(r"^test\s+(\S+)\s+\.\.\.\s+ok\s*$", re.MULTILINE)
BENCH_PASS_RE = re.compile(r"^\s*(bmb bench:\s+PASS\b.*)$", re.MULTILINE)
BENCH_BACKEND_RE = re.compile(r"^\s*Host:.*backend:\s*([A-Za-z0-9_-]+)\)", re.MULTILINE)

BMB_GPU_METAL_TESTS = (
    "gpu_sums_host_buffer_in_place",
    "tickets_match_synchronous_results",
    "align_session_rejects_zero_capacity",
)
BMB_ALIGN_METAL_TESTS = (
    "long_rescue_windows_match_cpu",
    "bounded_launches_match_one_launch",
    "every_kernel_width_matches_cpu",
    "paired_calls_match_cpu",
    "out_of_range_scoring_goes_to_the_cpu",
)
BMB_DV_GPU_TESTS = (
    "gpu_bootstrap_repairs_long_fragments_and_reuses_model",
    "gpu_wave31_pair_mapq",
    "gpu_k51_recovers_copy_42",
)


def strip_ansi(text: str) -> str:
    return ANSI_ESCAPE_RE.sub("", text)


def parse_cargo_test_output(output: str) -> dict[str, Any]:
    clean = strip_ansi(output)
    matches = list(CARGO_TEST_RESULT_RE.finditer(clean))
    passed = sum(int(m.group(2)) for m in matches)
    failed = sum(int(m.group(3)) for m in matches)
    ignored = sum(int(m.group(4)) for m in matches)
    all_ok = bool(matches) and all(m.group(1) == "ok" for m in matches)
    passed_tests = set(CARGO_TEST_CASE_OK_RE.findall(clean))
    return {
        "summaries": len(matches),
        "passed": passed,
        "failed": failed,
        "ignored": ignored,
        "all_ok": all_ok,
        "passed_tests": passed_tests,
    }


def validate_exit_zero(proc: subprocess.CompletedProcess[str]) -> tuple[bool, str]:
    return proc.returncode == 0, ""


def validate_cargo_test(
    proc: subprocess.CompletedProcess[str],
    *,
    min_passed: int = 1,
    required_tests: tuple[str, ...] = (),
) -> tuple[bool, str]:
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    parsed = parse_cargo_test_output(combined)
    if proc.returncode != 0:
        if parsed["summaries"] > 0:
            return False, f"{parsed['passed']} passed, {parsed['failed']} failed"
        return False, ""
    if parsed["summaries"] == 0:
        return False, "no cargo test summary found"
    if not parsed["all_ok"] or parsed["failed"] > 0:
        return False, f"{parsed['passed']} passed, {parsed['failed']} failed"
    if parsed["passed"] < min_passed:
        return False, f"expected at least {min_passed} passed tests, got {parsed['passed']}"
    missing = [
        req
        for req in required_tests
        if not any(name == req or name.endswith(f"::{req}") for name in parsed["passed_tests"])
    ]
    if missing:
        return False, f"missing required GPU test(s): {', '.join(missing)}"
    return True, f"{parsed['passed']} passed, {parsed['failed']} failed"


def validate_doctor_metal_json(stdout: str) -> tuple[bool, str]:
    try:
        data = json.loads(stdout)
    except json.JSONDecodeError as exc:
        return False, f"invalid JSON from bmb doctor --json: {exc}"
    if not isinstance(data, dict):
        return False, "bmb doctor --json did not return a JSON object"

    host = data.get("host")
    if not isinstance(host, dict):
        return False, "bmb doctor --json missing host object"

    backend = host.get("gpu_backend")
    if backend != "metal":
        return False, f"expected host.gpu_backend == 'metal', got {backend!r}"

    gpu_name = host.get("gpu")
    if not isinstance(gpu_name, str) or not gpu_name.strip():
        return False, f"expected non-empty host.gpu device name, got {gpu_name!r}"

    bmb_info = data.get("bmb")
    if isinstance(bmb_info, dict):
        features = bmb_info.get("features")
        if isinstance(features, list) and "metal" not in features:
            return False, f"bmb.features missing 'metal': {features!r}"

    checks = data.get("checks")
    micro = checks.get("micro_bench") if isinstance(checks, dict) else None
    if not isinstance(micro, dict):
        return False, "bmb doctor --json missing checks.micro_bench object"

    gpu_error = micro.get("gpu_error")
    if gpu_error:
        return False, f"bmb doctor micro_bench reported gpu_error: {gpu_error}"

    gpu_skip = micro.get("gpu_skip_reason")
    if gpu_skip:
        return False, f"bmb doctor micro_bench skipped GPU: {gpu_skip}"

    bw = micro.get("gpu_sum_gib_s")
    if isinstance(bw, bool) or not isinstance(bw, (int, float)) or not math.isfinite(bw) or bw <= 0:
        return False, f"expected finite positive checks.micro_bench.gpu_sum_gib_s, got {bw!r}"

    kernel_ms = micro.get("gpu_kernel_ms")
    if kernel_ms is not None:
        if isinstance(kernel_ms, bool) or not isinstance(kernel_ms, (int, float)) or not math.isfinite(kernel_ms) or kernel_ms <= 0:
            return False, f"expected finite positive checks.micro_bench.gpu_kernel_ms, got {kernel_ms!r}"

    detail = f"backend={backend}, gpu={gpu_name.strip()}, gpu_sum_gib_s={bw:.1f}"
    if kernel_ms is not None:
        detail += f" ({kernel_ms:.2f} ms)"
    return True, detail


def validate_doctor_proc(proc: subprocess.CompletedProcess[str]) -> tuple[bool, str]:
    if proc.returncode != 0:
        return False, "bmb doctor failed"
    return validate_doctor_metal_json(proc.stdout)


def validate_bench_quick(output: str, *, require_metal_backend: bool = True) -> tuple[bool, str]:
    clean = strip_ansi(output)
    verdict_match = BENCH_PASS_RE.search(clean)
    if not verdict_match:
        return False, "missing explicit `bmb bench: PASS` verdict line"
    if require_metal_backend:
        backend_match = BENCH_BACKEND_RE.search(clean)
        if not backend_match:
            return False, "bmb bench did not report a backend"
        if backend_match.group(1) != "metal":
            return False, f"bmb bench reported non-metal backend: {backend_match.group(1)!r}"
    return True, verdict_match.group(1).strip()


def validate_bench_proc(proc: subprocess.CompletedProcess[str]) -> tuple[bool, str]:
    if proc.returncode != 0:
        return False, "bmb bench failed"
    combined = (proc.stdout + "\n" + proc.stderr).strip()
    return validate_bench_quick(combined, require_metal_backend=True)


def run_local_gates(
    worktree: Path,
    *,
    lock_path: str,
    run_metal_gate: bool,
    system: str | None = None,
) -> tuple[bool, list[str]]:
    reports: list[str] = []
    plat = (system or platform.system()).lower()

    if run_metal_gate and plat != "darwin":
        reports.append(
            f"- Metal GPU gate: FAIL (requires macOS / Apple Silicon, current platform is {plat!r}; pass --no-metal-gate to skip)"
        )
        return False, reports

    steps: list[tuple[str, list[str], Callable[[subprocess.CompletedProcess[str]], tuple[bool, str]]]] = [
        (
            "cargo test --workspace --locked",
            ["cargo", "test", "--workspace", "--locked"],
            lambda proc: validate_cargo_test(proc, min_passed=1),
        ),
    ]
    if run_metal_gate:
        # bam_stats_goldens needs the release CLI in a fresh worktree.
        build = ["cargo", "build", "--release", "-p", "bmb", "--features", "metal", "--locked"]
        steps.insert(0, (" ".join(build), build, validate_exit_zero))
        dv_cmd = [
            "cargo", "test", "-p", "bmb-dv", "--features", "metal", "--locked",
            "--", "--ignored", *BMB_DV_GPU_TESTS,
        ]
        steps.extend(
            [
                (
                    "cargo test -p bmb-gpu --features metal --locked",
                    ["cargo", "test", "-p", "bmb-gpu", "--features", "metal", "--locked"],
                    lambda proc: validate_cargo_test(
                        proc,
                        min_passed=1,
                        required_tests=BMB_GPU_METAL_TESTS,
                    ),
                ),
                (
                    "cargo test -p bmb-align --features metal --locked",
                    ["cargo", "test", "-p", "bmb-align", "--features", "metal", "--locked"],
                    lambda proc: validate_cargo_test(
                        proc,
                        min_passed=1,
                        required_tests=BMB_ALIGN_METAL_TESTS,
                    ),
                ),
                (
                    " ".join(dv_cmd),
                    dv_cmd,
                    lambda proc: validate_cargo_test(
                        proc,
                        min_passed=len(BMB_DV_GPU_TESTS),
                        required_tests=BMB_DV_GPU_TESTS,
                    ),
                ),
                (
                    "target/release/bmb doctor --json --bench-mib 64",
                    [str(worktree / "target/release/bmb"), "doctor", "--json", "--bench-mib", "64"],
                    validate_doctor_proc,
                ),
                (
                    "target/release/bmb bench --tier quick",
                    [str(worktree / "target/release/bmb"), "bench", "--tier", "quick"],
                    validate_bench_proc,
                ),
            ]
        )

    gate_env = os.environ.copy()
    if run_metal_gate:
        target = worktree.resolve() / "target"
        gate_env["CARGO_TARGET_DIR"] = str(target)
        gate_env["BMB_QC_BIN"] = str(target / "release/bmb")

    for label, cmd, validator in steps:
        wrapped = wrap_heavy(cmd, lock_path, system=system)
        proc = subprocess.run(wrapped, cwd=worktree, env=gate_env, text=True, capture_output=True)
        ok, detail = validator(proc)
        suffix = f"; {detail}" if detail else ""
        reports.append(f"- `{label}`: {'PASS' if ok else 'FAIL'} (exit {proc.returncode}{suffix})")
        if not ok:
            tail = "\n".join(proc.stdout.splitlines()[-16:] + proc.stderr.splitlines()[-8:])
            if tail:
                reports.append(f"  ```text\n  {tail}\n  ```")
            return False, reports

    if not run_metal_gate:
        reports.append("- Metal GPU gate: SKIPPED (`--no-metal-gate`)")

    return True, reports


def process_issue(args: argparse.Namespace, issue: dict[str, Any]) -> bool:
    issue_number = int(issue["number"])
    agent = select_agent_for_issue(issue, override=args.agent, default_agent=args.default_agent)
    if not agent:
        print(f"skip #{issue_number}: ambiguous agent:* labels", file=sys.stderr)
        return False

    ok_auth, auth_msg = verify_maintainer_labeler(args.repo, issue_number, args.allowed_labelers)
    if not ok_auth:
        print(f"skip #{issue_number}: {auth_msg}", file=sys.stderr)
        return False

    if not args.no_metal_gate and platform.system().lower() != "darwin":
        print(
            f"skip #{issue_number}: Metal gate requires macOS / Apple Silicon (pass --no-metal-gate to skip)",
            file=sys.stderr,
        )
        return False

    branch = f"agent/issue-{issue_number}-{agent}"
    print(f"claiming #{issue_number} ({agent}, {auth_msg}) -> branch {branch}")

    if args.dry_run:
        return True

    factory.run(
        [
            "gh", "issue", "edit", str(issue_number), "--repo", args.repo,
            "--add-assignee", "@me",
            "--remove-label", "ready-for-agent",
            "--add-label", "agent:running",
        ],
        check=False,
    )

    repo_root = Path(args.repo_dir).resolve()
    worktree_base = Path(args.worktree_root) if args.worktree_root else Path(tempfile.gettempdir()) / "bmb-factory-wt"
    worktree_base.mkdir(parents=True, exist_ok=True)
    worktree = worktree_base / f"issue-{issue_number}-{agent}"
    summary_file = worktree_base / f"issue-{issue_number}-summary.md"
    fallback_summary = worktree_base / f"issue-{issue_number}-fallback.md"
    for f in (summary_file, fallback_summary):
        if f.exists():
            f.unlink()

    try:
        factory.run(["git", "-C", str(repo_root), "fetch", args.remote, args.base])
        if worktree.exists():
            factory.run(["git", "-C", str(repo_root), "worktree", "remove", "--force", str(worktree)], check=False)
            if worktree.exists():
                shutil.rmtree(worktree)
        factory.run(
            [
                "git", "-C", str(repo_root), "worktree", "add",
                "-B", branch, str(worktree), f"{args.remote}/{args.base}",
            ]
        )

        comments = gh_json(["api", f"repos/{args.repo}/issues/{issue_number}/comments"])
        prompt = factory.render_prompt(
            issue=issue,
            comments=comments,
            mode="implement",
            agent=agent,
            branch=branch,
            plan_output_path=str(summary_file),
        )
        dv_tests = " ".join(BMB_DV_GPU_TESTS)
        prompt += (
            "\nAdditional local Apple Silicon / Metal worker note:\n"
            f"- Wrap heavy cargo/bmb runs with `{ ' '.join(wrap_heavy(['<cmd>'], args.lock_file)) }`.\n"
        )
        if not args.no_metal_gate:
            prompt += (
                "- Local Metal gates require real Apple Silicon GPU execution before opening a draft PR:\n"
                "  Build `cargo build --release -p bmb --features metal --locked` before workspace tests for BAM fixtures,\n"
                "  `cargo test -p bmb-gpu --features metal --locked`,\n"
                "  `cargo test -p bmb-align --features metal --locked`,\n"
                f"  `cargo test -p bmb-dv --features metal --locked -- --ignored {dv_tests}`,\n"
                "  `target/release/bmb doctor --json --bench-mib 64` (verifies `metal` backend + positive GPU bandwidth), and\n"
                "  `target/release/bmb bench --tier quick` (verifies explicit `bmb bench: PASS`).\n"
            )

        cli_cmd = build_agent_command(agent, prompt=prompt, fallback_summary=fallback_summary)
        cli_env = os.environ.copy()
        if agent == "gemini":
            cli_env.setdefault("GEMINI_CLI_TRUST_WORKSPACE", "true")
        print(f"running {agent} in {worktree} ...")
        agent_proc = subprocess.run(cli_cmd, cwd=worktree, env=cli_env)
        if agent_proc.returncode != 0:
            raise RuntimeError(f"{agent} CLI exited with code {agent_proc.returncode}")

        status = subprocess.run(["git", "status", "--porcelain"], cwd=worktree, text=True, capture_output=True, check=True).stdout.strip()
        if status:
            subprocess.run(["git", "add", "-A"], cwd=worktree, check=True)
            subprocess.run(["git", "commit", "-m", f"agent({agent}): address #{issue_number}"], cwd=worktree, check=True)

        ahead = subprocess.run(
            ["git", "rev-list", "--count", f"{args.remote}/{args.base}..HEAD"],
            cwd=worktree, text=True, capture_output=True, check=True,
        ).stdout.strip()
        if int(ahead) == 0:
            raise RuntimeError(f"agent produced no commits ahead of {args.remote}/{args.base}")

        gates_ok, gate_lines = run_local_gates(
            worktree,
            lock_path=args.lock_file,
            run_metal_gate=not args.no_metal_gate,
        )
        if not gates_ok:
            raise RuntimeError("local gate failed:\n" + "\n".join(gate_lines))

        subprocess.run(["git", "push", "--force-with-lease", "-u", args.remote, branch], cwd=worktree, check=True)

        agent_notes = factory.read_summary(str(summary_file), str(fallback_summary))
        pr_body = "\n".join(
            [
                f"Automated draft PR produced by local Apple Silicon / Metal worker (`agent:{agent}`).",
                "",
                f"Closes #{issue_number}",
                "",
                "### Agent report",
                agent_notes or "_No separate summary file written; see commit messages and diff._",
                "",
                "### Local Metal / workspace gates",
                *gate_lines,
            ]
        )
        issue_title = issue.get("title", f"Issue #{issue_number}").strip()
        existing = gh_json(["pr", "list", "--repo", args.repo, "--head", branch, "--state", "open", "--json", "url"])
        if existing:
            pr_url = existing[0]["url"]
            factory.run(["gh", "pr", "edit", pr_url, "--repo", args.repo, "--body", pr_body])
        else:
            pr_create = factory.run(
                [
                    "gh", "pr", "create",
                    "--repo", args.repo,
                    "--draft",
                    "--base", args.base,
                    "--head", branch,
                    "--title", f"{issue_title} (#{issue_number})",
                    "--body", pr_body,
                ]
            )
            pr_url = pr_create.stdout.strip().splitlines()[-1]

        factory.run(
            [
                "gh", "issue", "edit", str(issue_number), "--repo", args.repo,
                "--remove-label", "agent:running",
                "--add-label", "agent:review",
            ],
            check=False,
        )
        factory.run(
            [
                "gh", "issue", "comment", str(issue_number), "--repo", args.repo,
                "--body", f"Opened draft PR {pr_url} from local Metal worker (`agent:{agent}`).",
            ],
            check=False,
        )
        print(f"draft PR ready: {pr_url}")
        return True
    except Exception as exc:
        print(f"issue #{issue_number} failed: {exc}", file=sys.stderr)
        factory.run(
            [
                "gh", "issue", "edit", str(issue_number), "--repo", args.repo,
                "--remove-label", "agent:running",
                "--add-label", "needs-human",
            ],
            check=False,
        )
        factory.run(
            [
                "gh", "issue", "comment", str(issue_number), "--repo", args.repo,
                "--body", f"Local Metal worker (`agent:{agent}`) failed on #{issue_number}:\n\n```text\n{exc}\n```",
            ],
            check=False,
        )
        return False
    finally:
        if not args.keep_worktree and worktree.exists():
            factory.run(["git", "-C", str(repo_root), "worktree", "remove", "--force", str(worktree)], check=False)


def fetch_candidates(args: argparse.Namespace) -> list[dict[str, Any]]:
    if args.issue is not None:
        return [gh_json(["api", f"repos/{args.repo}/issues/{args.issue}"])]
    query = "state=open&labels=ready-for-agent&sort=created&direction=asc&per_page=50"
    if args.require_label:
        query = f"state=open&labels=ready-for-agent,{args.require_label}&sort=created&direction=asc&per_page=50"
    return gh_json(["api", f"repos/{args.repo}/issues?{query}"])


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Pull-based local Apple Silicon / Metal agent worker for bmb")
    p.add_argument("--repo", default="Baremetal-Bioinformatics/bmb", help="GitHub owner/repo")
    p.add_argument("--repo-dir", default=".", help="Path to local git clone of the repository")
    p.add_argument("--remote", default="origin", help="Git remote to fetch/push")
    p.add_argument("--base", default="main", help="Base branch name")
    p.add_argument("--require-label", default="", help="Only pick issues carrying this label (e.g. needs-metal)")
    p.add_argument("--issue", type=int, default=None, help="Process one specific issue number")
    p.add_argument("--agent", default="", choices=["", "claude", "codex", "gemini"], help="Force a specific local CLI agent")
    p.add_argument("--default-agent", default="claude", choices=["claude", "codex", "gemini"], help="Fallback agent when no agent:* label is set")
    p.add_argument("--allowed-labelers", default="", help="Comma-separated GitHub logins allowed to dispatch (default: any repo admin/write collaborator)")
    p.add_argument("--lock-file", default="/tmp/bmb-heavy.lock", help="Lock file for heavy builds/runs")
    p.add_argument("--worktree-root", default="", help="Directory for temporary isolated worktrees")
    p.add_argument(
        "--no-metal-gate",
        action="store_true",
        help="Skip macOS Metal-feature GPU tests, --features metal release build, doctor --json, and bench --tier quick",
    )
    p.add_argument("--allow-assigned", action="store_true", help="Also consider already-assigned issues")
    p.add_argument("--keep-worktree", action="store_true", help="Keep the git worktree after completion for debugging")
    p.add_argument("--dry-run", action="store_true", help="Print eligible issues without claiming or modifying anything")
    p.add_argument("--once", action="store_true", help="Process at most one eligible issue and exit")
    p.add_argument("--poll-seconds", type=int, default=300, help="Seconds between polls when running continuously")
    args = p.parse_args(argv)
    if args.allowed_labelers:
        args.allowed_labelers = {u.strip() for u in args.allowed_labelers.split(",") if u.strip()}
    else:
        args.allowed_labelers = None
    return args


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    while True:
        candidates = fetch_candidates(args)
        handled = False
        for issue in candidates:
            eligible, reason = is_issue_eligible(
                issue,
                require_label=args.require_label,
                allow_assigned=args.allow_assigned,
            )
            if not eligible:
                if args.dry_run or args.issue is not None:
                    print(f"skip #{issue.get('number')}: {reason}")
                continue
            handled = process_issue(args, issue)
            if args.once or args.issue is not None:
                return 0 if handled else 1
            if handled:
                break
        if args.dry_run or args.once or args.issue is not None:
            if not handled:
                print("no eligible issues found")
            return 0
        time.sleep(max(10, args.poll_seconds))


if __name__ == "__main__":
    raise SystemExit(main())
