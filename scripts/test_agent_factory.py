#!/usr/bin/env python3
"""Unit tests for scripts/agent_factory_ci.py and scripts/agent_factory_local.py."""

from __future__ import annotations

import json
import subprocess
import tempfile
import unittest
from pathlib import Path
import sys
from unittest import mock

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import agent_factory_ci as ci  # noqa: E402
import agent_factory_local as local  # noqa: E402


def make_issue(
    number: int = 42,
    *,
    state: str = "open",
    labels: list[str] | None = None,
    blocked_by: int = 0,
    assignees: list[dict] | None = None,
    is_pr: bool = False,
) -> dict:
    issue = {
        "number": number,
        "title": "Optimize Metal seed buffer binding",
        "body": "### Goal\nReduce launch overhead.",
        "state": state,
        "labels": [{"name": l} for l in (labels or [])],
        "assignees": assignees or [],
        "issue_dependencies_summary": {"blocked_by": blocked_by},
    }
    if is_pr:
        issue["pull_request"] = {"url": "https://example.invalid/pr/42"}
    return issue


class AgentFactoryCiTests(unittest.TestCase):
    def test_rejects_non_maintainer(self) -> None:
        for perm in ("none", "read", "triage"):
            d = ci.decide_route(
                event_name="issues",
                sender_permission=perm,
                issue=make_issue(labels=["ready-for-agent"]),
                trigger_label="ready-for-agent",
            )
            self.assertFalse(d["proceed"], f"expected reject for {perm}")

    def test_routes_default_claude_and_codex_and_gemini(self) -> None:
        for extra, want in [([], "claude"), (["agent:claude"], "claude"), (["agent:codex"], "codex"), (["agent:gemini"], "gemini")]:
            d = ci.decide_route(
                event_name="issues",
                sender_permission="admin",
                issue=make_issue(labels=["ready-for-agent", *extra]),
                trigger_label="ready-for-agent",
            )
            self.assertTrue(d["proceed"], d)
            self.assertEqual(d["mode"], "implement")
            self.assertEqual(d["agent"], want)

    def test_routes_when_provider_label_applied_after_ready(self) -> None:
        d = ci.decide_route(
            event_name="issues",
            sender_permission="write",
            issue=make_issue(labels=["ready-for-agent", "agent:gemini"]),
            trigger_label="agent:gemini",
        )
        self.assertTrue(d["proceed"])
        self.assertEqual(d["agent"], "gemini")

    def test_rejects_ambiguous_provider_labels(self) -> None:
        d = ci.decide_route(
            event_name="issues",
            sender_permission="admin",
            issue=make_issue(labels=["ready-for-agent", "agent:claude", "agent:codex"]),
            trigger_label="ready-for-agent",
        )
        self.assertFalse(d["proceed"])
        self.assertIn("comment", d)

    def test_skips_needs_metal_in_cloud_lane(self) -> None:
        d = ci.decide_route(
            event_name="issues",
            sender_permission="admin",
            issue=make_issue(labels=["ready-for-agent", "needs-metal", "agent:codex"]),
            trigger_label="ready-for-agent",
        )
        self.assertFalse(d["proceed"])
        self.assertIn("needs-metal", d["reason"])

    def test_allows_plan_even_with_needs_metal(self) -> None:
        d = ci.decide_route(
            event_name="issues",
            sender_permission="admin",
            issue=make_issue(labels=["agent:plan", "needs-metal", "agent:gemini"]),
            trigger_label="agent:plan",
        )
        self.assertTrue(d["proceed"])
        self.assertEqual(d["mode"], "plan")
        self.assertEqual(d["agent"], "gemini")

    def test_skips_blocked_or_running_or_closed(self) -> None:
        self.assertFalse(
            ci.decide_route(
                event_name="issues",
                sender_permission="admin",
                issue=make_issue(labels=["ready-for-agent"], blocked_by=1),
                trigger_label="ready-for-agent",
            )["proceed"]
        )
        self.assertFalse(
            ci.decide_route(
                event_name="issues",
                sender_permission="admin",
                issue=make_issue(labels=["ready-for-agent", "agent:running"]),
                trigger_label="ready-for-agent",
            )["proceed"]
        )
        self.assertFalse(
            ci.decide_route(
                event_name="issues",
                sender_permission="admin",
                issue=make_issue(state="closed", labels=["ready-for-agent"]),
                trigger_label="ready-for-agent",
            )["proceed"]
        )

    def test_workflow_dispatch_override(self) -> None:
        d = ci.decide_route(
            event_name="workflow_dispatch",
            sender_permission="admin",
            issue=make_issue(labels=["needs-metal"]),
            dispatch_mode="plan",
            dispatch_agent="codex",
        )
        self.assertTrue(d["proceed"])
        self.assertEqual(d["mode"], "plan")
        self.assertEqual(d["agent"], "codex")

    def test_prompt_and_fallback_summary(self) -> None:
        prompt = ci.render_prompt(
            issue=make_issue(labels=["ready-for-agent", "agent:codex"]),
            comments=[{"user": {"login": "maintainer"}, "body": "Keep RegBuf lifetime safe."}],
            mode="implement",
            agent="codex",
            branch="agent/issue-42-codex",
            plan_output_path="/tmp/summary.md",
        )
        self.assertIn("BEGIN ISSUE DATA (#42)", prompt)
        self.assertIn("Keep RegBuf lifetime safe.", prompt)
        self.assertIn("cargo test --workspace --locked", prompt)

        with tempfile.TemporaryDirectory() as td:
            primary = Path(td) / "primary.md"
            fallback = Path(td) / "fallback.md"
            fallback.write_text("Codex final message\n", encoding="utf-8")
            self.assertEqual(ci.read_summary(str(primary), str(fallback)), "Codex final message")
            primary.write_text("Explicit summary\n", encoding="utf-8")
            self.assertEqual(ci.read_summary(str(primary), str(fallback)), "Explicit summary")

    def test_clean_runner_artifacts(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            (root / "gha-creds-abc123.json").write_text("{}", encoding="utf-8")
            (root / ".gemini" / "commands").mkdir(parents=True)
            (root / ".gemini" / "commands" / "a.toml").write_text("x", encoding="utf-8")
            (root / "gemini-artifacts").mkdir()
            (root / "gemini-artifacts" / "stdout.log").write_text("hi", encoding="utf-8")
            (root / "keep.rs").write_text("fn main() {}", encoding="utf-8")
            ci.clean_runner_artifacts(root)
            self.assertFalse((root / "gha-creds-abc123.json").exists())
            self.assertFalse((root / ".gemini").exists())
            self.assertFalse((root / "gemini-artifacts").exists())
            self.assertTrue((root / "keep.rs").exists())


class AgentFactoryLocalTests(unittest.TestCase):
    def test_eligibility_and_metal_filter(self) -> None:
        ok, _ = local.is_issue_eligible(
            make_issue(labels=["ready-for-agent", "needs-metal"]),
            require_label="needs-metal",
        )
        self.assertTrue(ok)

        ok, reason = local.is_issue_eligible(
            make_issue(labels=["ready-for-agent"]),
            require_label="needs-metal",
        )
        self.assertFalse(ok)
        self.assertIn("needs-metal", reason)

        ok, _ = local.is_issue_eligible(
            make_issue(labels=["ready-for-agent", "needs-metal"], blocked_by=2),
            require_label="needs-metal",
        )
        self.assertFalse(ok)

        ok, _ = local.is_issue_eligible(
            make_issue(labels=["ready-for-agent", "needs-metal"], assignees=[{"login": "someone"}]),
            require_label="needs-metal",
        )
        self.assertFalse(ok)

    def test_latest_labeler(self) -> None:
        events = [
            {"event": "labeled", "label": {"name": "ready-for-agent"}, "actor": {"login": "alice"}},
            {"event": "unlabeled", "label": {"name": "ready-for-agent"}, "actor": {"login": "alice"}},
            {"event": "labeled", "label": {"name": "ready-for-agent"}, "actor": {"login": "bob"}},
            {"event": "labeled", "label": {"name": "needs-metal"}, "actor": {"login": "carol"}},
        ]
        self.assertEqual(local.latest_labeler(events, "ready-for-agent"), "bob")
        self.assertIsNone(local.latest_labeler(events, "agent:plan"))

    def test_wrap_heavy_and_cli_commands(self) -> None:
        self.assertEqual(local.wrap_heavy(["cargo", "test"], "/tmp/x.lock", system="Darwin"), ["lockf", "-k", "/tmp/x.lock", "cargo", "test"])
        self.assertEqual(local.wrap_heavy(["cargo", "test"], "/tmp/x.lock", system="Linux"), ["flock", "/tmp/x.lock", "cargo", "test"])

        fb = Path("/tmp/fb.md")
        self.assertEqual(local.build_agent_command("claude", prompt="hi", fallback_summary=fb, env={})[0], "claude")
        self.assertEqual(local.build_agent_command("codex", prompt="hi", fallback_summary=fb, env={})[:2], ["codex", "exec"])
        self.assertEqual(local.build_agent_command("gemini", prompt="hi", fallback_summary=fb, env={})[0], "gemini")
        self.assertEqual(
            local.build_agent_command("gemini", prompt="hi", fallback_summary=fb, env={"BMB_GEMINI_CMD": "agy --mode accept-edits --disable-slash-commands -p"}),
            ["agy", "--mode", "accept-edits", "--disable-slash-commands", "-p", "hi"],
        )

    @staticmethod
    def _proc(stdout: str = "", stderr: str = "", returncode: int = 0) -> subprocess.CompletedProcess[str]:
        return subprocess.CompletedProcess(args=[], returncode=returncode, stdout=stdout, stderr=stderr)

    @staticmethod
    def _doctor_json(
        *,
        backend: str = "metal",
        gpu: str | None = "Apple M4 Max",
        features: list[str] | None = None,
        gpu_sum_gib_s: float | None = 185.4,
        gpu_kernel_ms: float | None = 0.34,
        gpu_error: str | None = None,
        gpu_skip_reason: str | None = None,
    ) -> str:
        payload = {
            "schema": "bmb-doctor/2",
            "bmb": {
                "version": "0.1.0",
                "build_profile": "release",
                "features": ["metal", "mimalloc"] if features is None else features,
            },
            "host": {
                "arch": "aarch64",
                "cpu": "Apple M4 Max",
                "gpu": gpu,
                "gpu_backend": backend,
            },
            "checks": {
                "quality_sum_selfcheck": {"status": "PASS", "cases": 64},
                "micro_bench": {
                    "mib": 64,
                    "cpu_sum_gib_s": 22.1,
                    "gpu_sum_gib_s": gpu_sum_gib_s,
                    "gpu_kernel_ms": gpu_kernel_ms,
                    "gpu_skip_reason": gpu_skip_reason,
                    "gpu_error": gpu_error,
                },
            },
        }
        return json.dumps(payload)

    def _happy_metal_outputs(self) -> list[subprocess.CompletedProcess[str]]:
        ws_out = (
            "running 12 tests\n"
            "test cli_schema::tests::docs_show_only_real_flags ... ok\n"
            "test result: ok. 12 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.10s\n"
        )
        gpu_out = (
            "running 8 tests\n"
            "test dv::tests::align_session_rejects_zero_capacity ... ok\n"
            "test fused::tests::tickets_match_synchronous_results ... ok\n"
            "test tests::gpu_sums_host_buffer_in_place ... ok\n"
            "test result: ok. 8 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.20s\n"
            "running 0 tests\n"
            "test result: ok. 0 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.00s\n"
        )
        align_out = (
            "running 5 tests\n"
            + "\n".join(f"test {name} ... ok" for name in local.BMB_ALIGN_METAL_TESTS)
            + "\ntest result: ok. 5 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.40s\n"
        )
        dv_out = (
            "running 3 tests\n"
            + "\n".join(f"test align::tests::{name} ... ok" for name in local.BMB_DV_GPU_TESTS)
            + "\ntest result: ok. 3 passed; 0 failed; 0 ignored; 0 measured; 25 filtered out; finished in 1.10s\n"
            "running 0 tests\n"
            "test result: ok. 0 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.00s\n"
        )
        bench_out = (
            "\n"
            "bmb bench: PASS — 7/7 artifacts identical; 12 VCF records\n"
            "  Host:     Apple M4 Max (64 GiB, backend: metal)\n"
        )
        return [
            self._proc(stdout=""),
            self._proc(stdout=ws_out),
            self._proc(stdout=gpu_out),
            self._proc(stdout=align_out),
            self._proc(stdout=dv_out),
            self._proc(stdout=self._doctor_json()),
            self._proc(stdout=bench_out),
        ]

    def test_metal_build_failure_stops_before_fixtures(self) -> None:
        with mock.patch.object(local.subprocess, "run", return_value=self._proc(stdout="", returncode=101)) as run:
            ok, reports = local.run_local_gates(
                Path("/tmp/wt"), lock_path="/tmp/test.lock", run_metal_gate=True, system="Darwin",
            )
        self.assertFalse(ok)
        run.assert_called_once()
        self.assertIn("cargo build --release", reports[0])

    def test_bench_pass_without_backend_is_insufficient(self) -> None:
        self.assertFalse(local.validate_bench_quick("bmb bench: PASS")[0])

    def test_run_local_gates_metal_happy_path(self) -> None:
        responses = self._happy_metal_outputs()
        with mock.patch.object(local.subprocess, "run", side_effect=responses) as m_run:
            ok, reports = local.run_local_gates(
                Path("/tmp/wt"),
                lock_path="/tmp/test.lock",
                run_metal_gate=True,
                system="Darwin",
            )
        self.assertTrue(ok, reports)
        self.assertEqual(m_run.call_count, 7)
        cmds = [call.args[0] for call in m_run.call_args_list]
        for cmd in cmds:
            self.assertEqual(cmd[:3], ["lockf", "-k", "/tmp/test.lock"])
        self.assertEqual(cmds[0][3:], ["cargo", "build", "--release", "-p", "bmb", "--features", "metal", "--locked"])
        gate_env = m_run.call_args_list[1].kwargs["env"]
        self.assertEqual(gate_env["BMB_QC_BIN"], str(Path("/tmp/wt").resolve() / "target/release/bmb"))
        self.assertEqual(cmds[1][3:], ["cargo", "test", "--workspace", "--locked"])
        self.assertEqual(cmds[2][3:], ["cargo", "test", "-p", "bmb-gpu", "--features", "metal", "--locked"])
        self.assertEqual(cmds[3][3:], ["cargo", "test", "-p", "bmb-align", "--features", "metal", "--locked"])
        self.assertEqual(
            cmds[4][3:],
            ["cargo", "test", "-p", "bmb-dv", "--features", "metal", "--locked", "--", "--ignored", *local.BMB_DV_GPU_TESTS],
        )
        self.assertEqual(cmds[5][3:], ["/tmp/wt/target/release/bmb", "doctor", "--json", "--bench-mib", "64"])
        self.assertEqual(cmds[6][3:], ["/tmp/wt/target/release/bmb", "bench", "--tier", "quick"])

        joined = "\n".join(reports)
        self.assertIn("8 passed, 0 failed", joined)
        self.assertIn("5 passed, 0 failed", joined)
        self.assertIn("3 passed, 0 failed", joined)
        self.assertIn("backend=metal", joined)
        self.assertIn("gpu_sum_gib_s=185.4", joined)
        self.assertIn("bmb bench: PASS", joined)

    def test_run_local_gates_rejects_cpu_only_doctor_json(self) -> None:
        bad_doctors = [
            self._doctor_json(backend="none", gpu=None, features=["mimalloc"], gpu_sum_gib_s=None, gpu_kernel_ms=None),
            self._doctor_json(backend="metal", gpu_sum_gib_s=0.0),
            self._doctor_json(backend="metal", gpu_sum_gib_s=None, gpu_error="Metal unavailable"),
            self._doctor_json(backend="metal", gpu_skip_reason="discrete_cuda_vram_staging"),
            self._doctor_json(backend="metal", features=["mimalloc"]),
            "not json at all",
        ]
        for bad_json in bad_doctors:
            responses = self._happy_metal_outputs()
            responses[5] = self._proc(stdout=bad_json)
            with mock.patch.object(local.subprocess, "run", side_effect=responses) as m_run:
                ok, reports = local.run_local_gates(
                    Path("/tmp/wt"),
                    lock_path="/tmp/test.lock",
                    run_metal_gate=True,
                    system="Darwin",
                )
            self.assertFalse(ok, f"expected reject for doctor output: {bad_json!r}")
            self.assertEqual(m_run.call_count, 6)
            self.assertIn("FAIL", "\n".join(reports))

        ok_nan, _ = local.validate_doctor_metal_json(
            '{"host":{"gpu_backend":"metal","gpu":"Apple M4"},"checks":{"micro_bench":{"gpu_sum_gib_s":NaN}}}'
        )
        self.assertFalse(ok_nan)

    def test_run_local_gates_rejects_zero_test_matches_and_missing_gpu_tests(self) -> None:
        # 1) Zero tests matched for bmb-dv ignored GPU tests (even with exit 0)
        responses = self._happy_metal_outputs()
        responses[4] = self._proc(
            stdout="running 0 tests\ntest result: ok. 0 passed; 0 failed; 0 ignored; 0 measured; 28 filtered out; finished in 0.00s\n"
        )
        with mock.patch.object(local.subprocess, "run", side_effect=responses) as m_run:
            ok, reports = local.run_local_gates(
                Path("/tmp/wt"),
                lock_path="/tmp/test.lock",
                run_metal_gate=True,
                system="Darwin",
            )
        self.assertFalse(ok)
        self.assertEqual(m_run.call_count, 5)
        self.assertIn("expected at least 3 passed tests, got 0", "\n".join(reports))

        # 2) bmb-gpu runs only CPU-only stub/unit tests, omitting Metal GPU tests
        responses = self._happy_metal_outputs()
        responses[2] = self._proc(
            stdout="running 1 test\ntest tests::stub_reports_unavailable ... ok\ntest result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out;\n"
        )
        with mock.patch.object(local.subprocess, "run", side_effect=responses) as m_run:
            ok, reports = local.run_local_gates(
                Path("/tmp/wt"),
                lock_path="/tmp/test.lock",
                run_metal_gate=True,
                system="Darwin",
            )
        self.assertFalse(ok)
        self.assertEqual(m_run.call_count, 3)
        self.assertIn("gpu_sums_host_buffer_in_place", "\n".join(reports))

        # 3) bmb-align runs unit tests without tests/ksw_align2_gpu.rs
        responses = self._happy_metal_outputs()
        responses[3] = self._proc(
            stdout="running 4 tests\ntest ksw::tests::basic ... ok\ntest result: ok. 4 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out;\n"
        )
        with mock.patch.object(local.subprocess, "run", side_effect=responses) as m_run:
            ok, reports = local.run_local_gates(
                Path("/tmp/wt"),
                lock_path="/tmp/test.lock",
                run_metal_gate=True,
                system="Darwin",
            )
        self.assertFalse(ok)
        self.assertEqual(m_run.call_count, 4)
        self.assertIn("long_rescue_windows_match_cpu", "\n".join(reports))

    def test_run_local_gates_rejects_failed_gpu_tests(self) -> None:
        responses = self._happy_metal_outputs()
        responses[2] = self._proc(
            stdout=(
                "running 8 tests\n"
                "test tests::gpu_sums_host_buffer_in_place ... FAILED\n"
                "test result: FAILED. 7 passed; 1 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.15s\n"
            ),
            returncode=101,
        )
        with mock.patch.object(local.subprocess, "run", side_effect=responses) as m_run:
            ok, reports = local.run_local_gates(
                Path("/tmp/wt"),
                lock_path="/tmp/test.lock",
                run_metal_gate=True,
                system="Darwin",
            )
        self.assertFalse(ok)
        self.assertEqual(m_run.call_count, 3)
        joined = "\n".join(reports)
        self.assertIn("FAIL (exit 101; 7 passed, 1 failed)", joined)

    def test_run_local_gates_rejects_weak_bench_pass_and_cpu_bench_backend(self) -> None:
        # Substring "PASS" in unrelated text must not satisfy explicit `bmb bench: PASS`
        responses = self._happy_metal_outputs()
        responses[6] = self._proc(stdout="note: PASS criteria not met\nbmb bench: FAIL — 1 of 7 artifacts differ\n")
        with mock.patch.object(local.subprocess, "run", side_effect=responses):
            ok, reports = local.run_local_gates(
                Path("/tmp/wt"),
                lock_path="/tmp/test.lock",
                run_metal_gate=True,
                system="Darwin",
            )
        self.assertFalse(ok)
        self.assertIn("missing explicit `bmb bench: PASS`", "\n".join(reports))

        # `bmb bench: PASS` with CPU-only backend line must be rejected
        responses = self._happy_metal_outputs()
        responses[6] = self._proc(
            stdout="bmb bench: PASS — 7/7 artifacts identical\n  Host: Apple M4 (24 GiB, backend: none)\n"
        )
        with mock.patch.object(local.subprocess, "run", side_effect=responses):
            ok, reports = local.run_local_gates(
                Path("/tmp/wt"),
                lock_path="/tmp/test.lock",
                run_metal_gate=True,
                system="Darwin",
            )
        self.assertFalse(ok)
        self.assertIn("non-metal backend", "\n".join(reports))

    def test_run_local_gates_preserves_no_metal_gate(self) -> None:
        ws_out = "test result: ok. 12 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out;\n"
        for plat in ("Darwin", "Linux"):
            with mock.patch.object(local.subprocess, "run", return_value=self._proc(stdout=ws_out)) as m_run:
                ok, reports = local.run_local_gates(
                    Path("/tmp/wt"),
                    lock_path="/tmp/test.lock",
                    run_metal_gate=False,
                    system=plat,
                )
            self.assertTrue(ok, reports)
            self.assertEqual(m_run.call_count, 1)
            self.assertIn("SKIPPED (`--no-metal-gate`)", "\n".join(reports))

    def test_run_local_gates_rejects_non_darwin_when_metal_gate_enabled(self) -> None:
        with mock.patch.object(local.subprocess, "run") as m_run:
            ok, reports = local.run_local_gates(
                Path("/tmp/wt"),
                lock_path="/tmp/test.lock",
                run_metal_gate=True,
                system="Linux",
            )
        self.assertFalse(ok)
        self.assertEqual(m_run.call_count, 0)
        self.assertIn("requires macOS / Apple Silicon", "\n".join(reports))

    def test_parse_cargo_test_output_strips_ansi(self) -> None:
        colored = (
            "test tests::gpu_sums_host_buffer_in_place ... \x1b[32mok\x1b[0m\n"
            "test result: \x1b[32mok\x1b[0m. 1 passed; 0 failed; 0 ignored; 0 measured; 0 filtered out; finished in 0.02s\n"
        )
        parsed = local.parse_cargo_test_output(colored)
        self.assertTrue(parsed["all_ok"])
        self.assertEqual(parsed["passed"], 1)
        self.assertEqual(parsed["failed"], 0)
        self.assertIn("tests::gpu_sums_host_buffer_in_place", parsed["passed_tests"])


if __name__ == "__main__":
    unittest.main()
