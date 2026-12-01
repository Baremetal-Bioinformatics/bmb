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
import build_board  # noqa: E402
import migrate_evidence  # noqa: E402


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
        "schema": check_evidence.BENCH_SCHEMA,
        "pipeline": "sarek-3.10.0-germline",
        "descriptor_sha256": "a" * 64,
        "reference_identity": sha,
        "tier": "quick-synthetic-v1",
        "hardware_class": {"chip_model": "Apple M4 Pro", "memory_tier_gib": 24, "backend": "metal"},
        "energy_source_class": None,
        "machine_fingerprint": "b" * 64,
        "verdict": "PASS",
        "verdict_reason": f"{len(artifacts)}/{len(artifacts)} identical",
        "created_at": "2026-11-24T00:00:00Z",
        "nomics": {
            "version": "0.1.0",
            "commit": "abcdef123456",
            "build_profile": "release",
            "features": ["metal"],
        },
        "host": {
            "arch": "aarch64", "cpu": "Apple M4 Pro", "cores": 14, "memory_gib": 24,
            "gpu_backend": "metal",
        },
        "profile": {"id": "apple-metal-compact", "sha256": "c" * 64},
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


def valid_doctor_evidence() -> dict:
    bench = valid_quick_evidence()
    keys = ("pipeline", "descriptor_sha256", "hardware_class", "machine_fingerprint", "host", "profile", "nomics")
    return {
        "schema": check_evidence.DOCTOR_SCHEMA,
        **{key: bench[key] for key in keys},
        "reference_identity": None,
        "tier": None,
        "energy_source_class": None,
        "checks": {"quality_sum_selfcheck": {"status": "PASS"}, "micro_bench": None},
    }


def valid_energy_evidence(source: str, source_class: str) -> dict:
    ev = valid_quick_evidence()
    ev["energy_source_class"] = source_class
    energy = {"source": source, "wh": 0.1, "avg_watts": 2400}
    if source_class == "wall-meter":
        energy["attached"] = "user"
    ev["metrics"]["energy"] = energy
    return ev


class CheckEvidenceTests(unittest.TestCase):
    def _validate(self, obj: dict, **kwargs) -> list[str]:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "ev.json"
            p.write_text(seal_json(obj), encoding="utf-8")
            return check_evidence.validate_file(p, **kwargs)

    def test_valid_quick_evidence_passes(self) -> None:
        self.assertEqual(self._validate(valid_quick_evidence()), [])

    def test_valid_doctor_evidence_passes(self) -> None:
        self.assertEqual(self._validate(valid_doctor_evidence()), [])

    def test_v2_required_identity_fields(self) -> None:
        required = {
            "schema": {},
            "pipeline": 1,
            "descriptor_sha256": "bad-hash",
            "reference_identity": False,
            "tier": [],
            "hardware_class": [],
            "hardware_class.chip_model": 2,
            "hardware_class.memory_tier_gib": True,
            "hardware_class.backend": ["metal"],
            "profile": False,
            "profile.id": [],
            "profile.sha256": "bad-hash",
            "energy_source_class": "estimated",
            "machine_fingerprint": "host.example.org",
        }
        for fixture in (valid_quick_evidence, valid_doctor_evidence):
            for field, invalid in required.items():
                for missing in (True, False):
                    with self.subTest(schema=fixture()["schema"], field=field, missing=missing):
                        record = fixture()
                        parent, _, name = field.rpartition(".")
                        target = record[parent] if parent else record
                        if missing:
                            del target[name]
                        else:
                            target[name] = invalid
                        errs = self._validate(record)
                        self.assertTrue(any(field in e for e in errs), errs)

    def test_energy_classes_must_agree_with_measurement(self) -> None:
        for source, source_class in {
            "macos:powermetrics": "soc-telemetry",
            "linux:rapl": "package-telemetry",
            "linux:nvidia-smi+rapl": "package-telemetry",
            "linux:amdgpu-hwmon+rapl": "package-telemetry",
            "linux:nvidia-smi": "gpu-only",
            "linux:amdgpu-hwmon": "gpu-only",
            "external wall meter": "wall-meter",
        }.items():
            with self.subTest(source=source):
                ev = valid_energy_evidence(source, source_class)
                self.assertEqual(self._validate(ev), [])
                ev["metrics"]["energy"] = None
                self.assertIn("energy_source_class must be null when metrics.energy is null", self._validate(ev))

    def test_rejects_energy_without_source_class(self) -> None:
        for missing in (True, False):
            with self.subTest(missing=missing):
                ev = valid_energy_evidence("linux:nvidia-smi", "gpu-only")
                if missing:
                    del ev["energy_source_class"]
                else:
                    ev["energy_source_class"] = None
                self.assertIn("energy_source_class must match metrics.energy.source", self._validate(ev))

    def test_rejects_energy_class_outside_the_defined_set(self) -> None:
        ev = valid_energy_evidence("linux:rapl", "whole-system")
        self.assertIn(
            "energy_source_class must be a known class for measured energy, or null", self._validate(ev),
        )

    def test_rejects_wall_meter_without_user_attachment(self) -> None:
        ev = valid_energy_evidence("external wall meter", "wall-meter")
        energy = ev["metrics"]["energy"]
        del energy["attached"]
        error = "metrics.energy.attached must be 'user' for wall-meter energy"
        self.assertIn(error, self._validate(ev))
        energy["attached"] = "automatic"
        self.assertIn(error, self._validate(ev))

    def test_rejects_energy_source_class_mismatch(self) -> None:
        for source, wrong_class in (
            ("linux:nvidia-smi+rapl", "gpu-only"),
            ("linux:nvidia-smi", "wall-meter"),
            ("external wall meter", "gpu-only"),
        ):
            with self.subTest(source=source, source_class=wrong_class):
                ev = valid_energy_evidence(source, wrong_class)
                self.assertIn("energy_source_class must match metrics.energy.source", self._validate(ev))

    def test_rejects_unknown_energy_source(self) -> None:
        ev = valid_energy_evidence("unrecognized meter", "wall-meter")
        self.assertIn("metrics.energy.source must be a known energy source", self._validate(ev))

    def test_wall_meter_telemetry_requires_matching_class(self) -> None:
        ev = valid_energy_evidence("external wall meter", "wall-meter")
        telemetry = {"source": "macos:powermetrics", "wh": 0.01, "avg_watts": 20}
        ev["metrics"]["energy"]["telemetry"] = telemetry
        error = "energy_source_class must match metrics.energy.telemetry.source"
        self.assertIn(error, self._validate(ev))
        telemetry["energy_source_class"] = "gpu-only"
        self.assertIn(error, self._validate(ev))
        telemetry["energy_source_class"] = "soc-telemetry"
        self.assertEqual(self._validate(ev), [])

    def test_migrates_v1_and_board_rejects_unmigrated_files(self) -> None:
        for fixture in (valid_quick_evidence, valid_doctor_evidence):
            with self.subTest(schema=fixture()["schema"]), tempfile.TemporaryDirectory() as td:
                old = fixture()
                expected_schema = old["schema"]
                old["schema"] = expected_schema.removesuffix("/2") + "/1"
                for key in (
                    "pipeline", "descriptor_sha256", "reference_identity", "tier",
                    "hardware_class", "energy_source_class", "machine_fingerprint",
                ):
                    del old[key]
                del old["profile"]["sha256"]
                text = seal_json(old)
                path = Path(td) / "v1.json"
                path.write_text(text, encoding="utf-8")
                with self.assertRaisesRegex(SystemExit, "unrecognized schema"):
                    build_board.load_entries(Path(td))
                with self.assertRaisesRegex(ValueError, "seal mismatch"):
                    migrate_evidence.migrate(text.replace("Apple M4 Pro", "Apple M4 Max"))
                upgraded = migrate_evidence.migrate(text)
                path.write_text(upgraded, encoding="utf-8")
                self.assertEqual(check_evidence.validate_file(path), [])
                data = json.loads(upgraded)
                self.assertEqual(data["schema"], expected_schema)
                self.assertEqual(data["machine_fingerprint"], "migrated-from-v1")
                self.assertEqual(data["descriptor_sha256"], "migrated-from-v1")
                self.assertEqual(data["profile"]["sha256"], "migrated-from-v1")
                self.assertNotEqual(data["report_sha256"], json.loads(text)["report_sha256"])
                for key in old.keys() - {"schema", "profile"}:
                    self.assertEqual(data[key], old[key], key)
                benches, probes = build_board.load_entries(Path(td))
                self.assertEqual([row["pipeline"] for row in benches + probes], ["sarek-3.10.0-germline"])
                self.assertEqual([row["schema"] for row in benches + probes], [expected_schema])

    def test_board_groups_benchmarks_by_pipeline(self) -> None:
        rows = [
            {"pipeline": "sarek-3.10.0-germline", "tier": "tier0-wes-20261008-r1"},
            {"pipeline": "mutect2-example", "tier": "t"},
            {"pipeline": "sarek-3.10.0-germline", "tier": "quick-synthetic-v1"},
        ]
        grouped = build_board.by_pipeline(rows)
        self.assertEqual(sorted(grouped), ["mutect2-example", "sarek-3.10.0-germline"])
        self.assertEqual(len(grouped["sarek-3.10.0-germline"]), 2)
        self.assertIn("quick-synthetic-v1", build_board.SMOKE_TIERS)

    def test_rejects_minimal_pass_with_zero_artifacts(self) -> None:
        minimal = {
            "schema": check_evidence.BENCH_SCHEMA,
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
