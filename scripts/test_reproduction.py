#!/usr/bin/env python3
"""Fixture coverage for benchmark reproduction and board presentation."""

import json
import unittest

import build_board
from reproduction import hardware_classes


def row(i, **overrides):
    return {
        "file": f"{i}.json", "account": f"user{i}", "rerun_of": None,
        "machine_fingerprint": f"{i:064x}", "report_sha256": f"{i + 10:064x}",
        "pipeline": "pipeline", "descriptor_sha256": "descriptor", "reference_identity": "golden",
        "hardware_class": {"chip_model": "M4", "backend": "metal", "memory_tier_gib": 24},
        "tier": "wes", "artifact_digests": {"x": "abc", "y": "def"},
        "energy_source_class": "wall-meter", "energy_wh": 2, "wall_s": 10, **overrides,
    }


def classify(*rows):
    group, = hardware_classes(rows)
    return group


class ReproductionTests(unittest.TestCase):
    def test_inclusive_boundaries_and_order_independent_digests(self):
        group = classify(row(1, wall_s=8.5, energy_wh=1.6),
                         row(2, wall_s=11.5, energy_wh=2.4, artifact_digests={"y": "def", "x": "abc"}))
        self.assertEqual((group["level"], group["n"]), ("reproduced", 2))
        self.assertEqual(group["median_wall_s"], 10)
        self.assertEqual(group["wall_s_spread"], {"min": 8.5, "max": 11.5})
        self.assertEqual(group["energy_by_class"]["wall-meter"], {"median_wh": 2, "n": 2})

    def test_independence(self):
        for change in ({"account": "USER1"}, {"machine_fingerprint": row(1)["machine_fingerprint"]},
                       {"account": None}, {"machine_fingerprint": "unavailable"},
                       {"machine_fingerprint": "migrated-from-v1"}, {"report_sha256": row(1)["report_sha256"]}):
            with self.subTest(change=change):
                group = classify(row(1), row(2, **change))
                self.assertEqual((group["level"], group["n"]), ("gated", 1))

    def test_largest_independent_set(self):
        group = classify(row(1), row(2, account="user1"), row(3, machine_fingerprint=row(1)["machine_fingerprint"]))
        self.assertEqual(group["n"], 2)
        self.assertEqual(len(group["members"]), 3)

    def test_attested_pair_only(self):
        a, b, c = [row(i, account="same", machine_fingerprint="unavailable") for i in range(3)]
        build_board.apply_provenance([a, b, c], {b["file"]: {"account": "same", "rerun_of": a["file"]}})
        self.assertEqual(b["provenance_type"], "maintainer-rerun")
        self.assertEqual(classify(a, b)["level"], "reproduced")
        self.assertEqual(classify(b, c)["level"], "gated")
        self.assertEqual(classify(dict(a, account=None), b)["level"], "gated")

    def test_group_wide_disagreements(self):
        for change, metric in (({"wall_s": 11.501}, "wall_s"), ({"energy_wh": 2.401}, "energy_wh"),
                               ({"artifact_digests": {"x": "abc"}}, "artifact_digests")):
            with self.subTest(metric=metric):
                group = classify(row(1), row(2), row(3, account=None, **change))
                self.assertEqual(group["level"], "gated")
                self.assertEqual(group["members"], ["1.json", "2.json", "3.json"])
                self.assertIn(metric, group["disagreements"]["3.json"])

    def test_energy_by_source(self):
        group = classify(row(1), row(2, energy_source_class="gpu-only", energy_wh=0.01),
                         row(3, energy_source_class=None, energy_wh=None))
        self.assertEqual(group["level"], "reproduced")
        self.assertEqual(group["energy_by_class"], {"wall-meter": {"median_wh": 2, "n": 1},
                                                   "gpu-only": {"median_wh": 0.01, "n": 1}})

    def test_group_identity(self):
        original = row(1)
        for key in ("pipeline", "descriptor_sha256", "reference_identity", "tier"):
            with self.subTest(key=key):
                self.assertEqual(len(hardware_classes([original, row(2, **{key: "other"})])), 2)
        for key, value in (("chip_model", "M5"), ("memory_tier_gib", 32), ("backend", "none")):
            hardware = {**original["hardware_class"], key: value}
            self.assertEqual(len(hardware_classes([original, row(2, hardware_class=hardware)])), 2)

    def test_board_levels_including_smoke(self):
        template = {"gpu": None, "cpu": "M4", "gpu_backend": "metal", "memory_gib": 24,
                    "profile_id": "test", "peak_rss_gb": None, "artifacts_pass": 2,
                    "artifacts_total": 2, "avg_watts": 10}
        ranked = [{**template, **row(i)} for i in (1, 2)]
        smoke = [dict(r, tier="quick-synthetic-v1", file="smoke-" + r["file"]) for r in ranked]
        board = build_board.make_board(ranked + smoke, [])
        md = build_board.render_markdown(board)
        self.assertNotIn("verified", json.dumps(board).lower())
        self.assertNotIn("verified", md.lower())
        self.assertEqual(md.count("smoke test, unranked"), 2)
        self.assertIn("reproduced (n=2)", md)
        self.assertEqual(len(board["pipelines"]["pipeline"]["hardware_classes"]), 1)


if __name__ == "__main__":
    unittest.main()
