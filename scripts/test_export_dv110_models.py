#!/usr/bin/env python3
"""Unit tests for `scripts/export_dv110_models.py` (no TensorFlow required)."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import export_dv110_models as exp


class TestExportDvModels(unittest.TestCase):
    def test_parse_example_info_valid(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "model.example_info.json"
            p.write_text(
                json.dumps(
                    {
                        "version": "1.10.0",
                        "shape": [150, 221, 10],
                        "channels": [1, 2, 3, 4, 5, 6, 7, 26, 9, 10],
                    }
                ),
                encoding="utf-8",
            )
            info = exp.parse_example_info(p)
            self.assertEqual(info["img_h"], 150)
            self.assertEqual(info["img_w"], 221)
            self.assertEqual(info["img_c"], 10)
            self.assertEqual(info["version"], "1.10.0")
            self.assertEqual(len(info["channels"]), 10)

    def test_parse_example_info_rejects_channel_mismatch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "bad.json"
            p.write_text(
                json.dumps({"shape": [100, 221, 7], "channels": [1, 2, 3]}),
                encoding="utf-8",
            )
            with self.assertRaises(ValueError):
                exp.parse_example_info(p)

    def test_build_model_spec_with_and_without_small_model(self) -> None:
        s1 = exp.build_model_spec(
            model_type="wgs",
            img_shape=(100, 221, 7),
            n_classes=3,
            sm_dims=(70, 750, 750),
            channels=[1, 2, 3, 4, 5, 6, 19],
            version="1.10.0",
        )
        self.assertEqual(s1["img_h"], 100)
        self.assertEqual(s1["sm_in_feats"], 70)
        self.assertEqual(s1["sm_hidden1"], 750)
        self.assertEqual(s1["sm_hidden2"], 750)

        s2 = exp.build_model_spec(
            model_type="custom",
            img_shape=(300, 221, 8),
            n_classes=3,
            sm_dims=None,
        )
        self.assertEqual(s2["sm_in_feats"], 0)
        self.assertEqual(s2["sm_hidden1"], 0)
        self.assertEqual(s2["sm_hidden2"], 0)

    def test_presets_cover_verified_gcs_layouts(self) -> None:
        self.assertEqual(exp.MODEL_PRESETS["pacbio"]["default_shape"], (100, 147, 10))
        self.assertEqual(exp.MODEL_PRESETS["ont"]["default_shape"], (100, 199, 10))
        self.assertIsNone(exp.MODEL_PRESETS["wes"]["smallmodel_rel"])
        self.assertEqual(exp.MODEL_PRESETS["deepsomatic_wgs"]["default_shape"], (200, 221, 7))
        self.assertIn("DeepSomatic/1.10.0", exp.MODEL_PRESETS["deepsomatic_wgs"]["gcs_base"])


if __name__ == "__main__":
    unittest.main()
