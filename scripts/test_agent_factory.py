#!/usr/bin/env python3
"""Unit tests for scripts/agent_factory_ci.py and scripts/agent_factory_local.py."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
import sys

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
            local.build_agent_command("gemini", prompt="hi", fallback_summary=fb, env={"BMB_GEMINI_CMD": "my-gemini --yolo"}),
            ["my-gemini", "--yolo", "hi"],
        )


if __name__ == "__main__":
    unittest.main()
