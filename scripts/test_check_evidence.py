#!/usr/bin/env python3
"""Unit tests for `scripts/check_evidence.py` fail-closed validation rules."""

from __future__ import annotations

import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_evidence  # noqa: E402


def seal_json(obj: dict) -> str:
    data = dict(obj)
    data["report_sha256"] = ""
    rendered = json.dumps(data, indent=2) + "\n"
    key = '"report_sha256": "'
    start = rendered.rfind(key) + len(key)
    digest = hashlib.sha256(rendered.encode("utf-8")).hexdigest()
    return rendered[:start] + digest + rendered[start:]


def valid_quick_evidence() -> dict:
    manifests = check_evidence.load_committed_manifests()
    sha, entries = manifests["quick-synthetic-v1.digest.tsv"]
    artifacts = [
        {
            "name": name,
            "comparator": "raw",
            "normalization": "test",
            "reference": {"sha256": d_sha, "count": cnt},
            "nomics": {"sha256": d_sha, "count": cnt},
            "status": "PASS",
            "first_difference": None,
        }
        for name, (d_sha, cnt) in sorted(entries.items())
    ]
    return {
        "schema": "nomics-evidence/1",
        "verdict": "PASS",
        "verdict_reason": f"{len(artifacts)}/{len(artifacts)} identical",
        "created_at": "2026-11-24T00:00:00Z",
        "nomics": {
            "version": "0.1.0",
            "commit": "abcdef123456",
            "build_profile": "release",
            "features": ["metal"],
        },
        "host": {"arch": "aarch64", "cpu": "Apple M4 Pro", "cores": 14, "memory_gib": 24},
        "profile": {"id": "apple-metal-compact"},
        "workload": {
            "tier": "quick-synthetic-v1",
            "pairs": 3200,
            "manifest": "quick-synthetic-v1.digest.tsv",
            "manifest_sha256": sha,
        },
        "metrics": {"wall_s": 0.15, "peak_rss_gb": 0.2, "energy": None, "stages_s": {}},
        "summary": {
            "artifacts": len(artifacts),
            "pass": len(artifacts),
            "fail": 0,
            "missing": 0,
            "empty": 0,
            "unreadable": 0,
        },
        "artifacts": artifacts,
    }


class CheckEvidenceTests(unittest.TestCase):
    def _validate(self, obj: dict, **kwargs) -> list[str]:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "ev.json"
            p.write_text(seal_json(obj), encoding="utf-8")
            return check_evidence.validate_file(p, **kwargs)

    def test_valid_quick_evidence_passes(self) -> None:
        self.assertEqual(self._validate(valid_quick_evidence()), [])

    def test_rejects_minimal_pass_with_zero_artifacts(self) -> None:
        minimal = {
            "schema": "nomics-evidence/1",
            "verdict": "PASS",
            "host": {"arch": "aarch64", "cpu": "Apple M4 Pro"},
        }
        errs = self._validate(minimal)
        self.assertTrue(any("build_profile" in e for e in errs), errs)
        self.assertTrue(any("artifacts" in e for e in errs), errs)
        self.assertTrue(any("manifest" in e for e in errs), errs)

    def test_rejects_missing_or_debug_build_profile(self) -> None:
        ev = valid_quick_evidence()
        del ev["nomics"]["build_profile"]
        self.assertTrue(any("build_profile" in e for e in self._validate(ev)))

        ev["nomics"]["build_profile"] = "debug"
        self.assertTrue(any("build_profile" in e for e in self._validate(ev)))
        self.assertEqual(self._validate(ev, allow_debug=True), [])

    def test_rejects_custom_manifest_hash_for_official_tier(self) -> None:
        ev = valid_quick_evidence()
        ev["workload"]["manifest_sha256"] = "0" * 64
        errs = self._validate(ev)
        self.assertTrue(any("manifest_sha256" in e for e in errs), errs)

    def test_rejects_missing_artifact_and_summary_mismatch(self) -> None:
        ev = valid_quick_evidence()
        ev["artifacts"].pop()
        errs = self._validate(ev)
        self.assertTrue(any("summary.artifacts" in e for e in errs), errs)
        self.assertTrue(any("missing 1 manifest entries" in e for e in errs), errs)

    def test_rejects_tampered_artifact_digest(self) -> None:
        ev = valid_quick_evidence()
        ev["artifacts"][0]["reference"]["sha256"] = "f" * 64
        ev["artifacts"][0]["nomics"]["sha256"] = "f" * 64
        errs = self._validate(ev)
        self.assertTrue(any("does not match committed manifest" in e for e in errs), errs)

    def test_rejects_tampered_seal(self) -> None:
        ev = valid_quick_evidence()
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "ev.json"
            text = seal_json(ev).replace("0.15", "0.01")
            p.write_text(text, encoding="utf-8")
            errs = check_evidence.validate_file(p)
            self.assertTrue(any("seal mismatch" in e for e in errs), errs)


if __name__ == "__main__":
    unittest.main()
