#!/usr/bin/env python3
"""Unit tests for `scripts/export_dv110_models.py` (no TensorFlow required)."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
import urllib.error
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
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
            shape_source="example_info",
        )
        self.assertEqual(s1["img_h"], 100)
        self.assertEqual(s1["sm_in_feats"], 70)
        self.assertEqual(s1["sm_hidden1"], 750)
        self.assertEqual(s1["sm_hidden2"], 750)
        self.assertEqual(s1["shape_source"], "example_info")

        s2 = exp.build_model_spec(
            model_type="custom",
            img_shape=(300, 221, 8),
            n_classes=3,
            sm_dims=None,
        )
        self.assertEqual(s2["sm_in_feats"], 0)
        self.assertEqual(s2["sm_hidden1"], 0)
        self.assertEqual(s2["sm_hidden2"], 0)

        with self.assertRaises(ValueError):
            exp.build_model_spec(
                model_type="custom",
                img_shape=(2048, 221, 7),
                n_classes=3,
                sm_dims=None,
            )

    def test_geometry_resolution_rejects_missing_metadata_and_signature_mismatches(self) -> None:
        # Custom or non-WGS with dynamic signature and no metadata must fail hard.
        with self.assertRaises(ValueError):
            exp.resolve_and_validate_geometry(
                model_type="custom",
                ci0=7,
                info=None,
                sig_shape=(None, None, 7),
                cli_img_shape=None,
            )
        with self.assertRaises(ValueError):
            exp.resolve_and_validate_geometry(
                model_type="deepsomatic_wgs",
                ci0=7,
                info=None,
                sig_shape=(None, None, 7),
                cli_img_shape=None,
            )

        # Static signature works without example_info.
        shape, _, _, src = exp.resolve_and_validate_geometry(
            model_type="custom",
            ci0=10,
            info=None,
            sig_shape=(150, 221, 10),
            cli_img_shape=None,
        )
        self.assertEqual(shape, (150, 221, 10))
        self.assertEqual(src, "savedmodel_signature")

        # Explicit --img-shape works when signature is dynamic.
        shape, _, _, src = exp.resolve_and_validate_geometry(
            model_type="custom",
            ci0=8,
            info=None,
            sig_shape=(None, None, 8),
            cli_img_shape=(200, 147, 8),
        )
        self.assertEqual(shape, (200, 147, 8))
        self.assertEqual(src, "cli")

        # Mismatch between example_info height and static signature must fail hard.
        with self.assertRaises(ValueError):
            exp.resolve_and_validate_geometry(
                model_type="deepsomatic_wgs",
                ci0=7,
                info={"img_h": 100, "img_w": 221, "img_c": 7, "channels": [], "version": ""},
                sig_shape=(200, 221, 7),
                cli_img_shape=None,
            )

        # WGS default remains supported when example_info is absent.
        shape, _, _, src = exp.resolve_and_validate_geometry(
            model_type="wgs",
            ci0=7,
            info=None,
            sig_shape=(None, None, 7),
            cli_img_shape=None,
        )
        self.assertEqual(shape, (100, 221, 7))
        self.assertEqual(src, "wgs_default")

    def test_download_only_ignores_404_on_example_info(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            def fake_dl_404(url: str, dst: Path) -> None:
                if url.endswith("model.example_info.json"):
                    raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
                dst.parent.mkdir(parents=True, exist_ok=True)
                dst.write_text("{}", encoding="utf-8")

            with mock.patch.object(exp, "download_file", side_effect=fake_dl_404):
                _, _, info_p = exp.download_dv110(Path(tmp), "wgs")
                self.assertIsNotNone(info_p)
                assert info_p is not None
                self.assertEqual(info_p.name, "example_info.json")

            def fake_dl_500(url: str, dst: Path) -> None:
                if url.endswith("model.example_info.json"):
                    raise urllib.error.HTTPError(url, 500, "Server Error", {}, None)
                dst.parent.mkdir(parents=True, exist_ok=True)
                dst.write_text("{}", encoding="utf-8")

            with mock.patch.object(exp, "download_file", side_effect=fake_dl_500):
                with self.assertRaises(urllib.error.HTTPError):
                    exp.download_dv110(Path(tmp), "wgs")

    def test_main_wgs_digest_mismatch_preserves_existing_and_cleans_goldens(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sm_dir = root / "savedmodel"
            sm_dir.mkdir()
            keras = root / "small.keras"
            keras.write_bytes(b"fake")
            outdir = root / "out"
            outdir.mkdir()
            existing_inc = outdir / "dv110_inception_v3_folded.bin"
            existing_inc.write_bytes(b"ORIGINAL_WEIGHTS")

            def fake_sm(keras_path: Path, out_path: Path, exp_sm: object) -> tuple[int, int, int, int]:
                out_path.write_bytes(b"bad_sm")
                return 70, 750, 750, 3

            def fake_inc(
                savedmodel_dir: Path, weights_out: Path, schedule_out: Path
            ) -> tuple[int, int, int, tuple[int | None, int | None, int | None]]:
                weights_out.write_bytes(b"bad_inc")
                schedule_out.write_text("CONV 1 0 0 2 2 0\n", encoding="utf-8")
                return 94, 7, 3, (100, 221, 7)

            def fake_golden(**kwargs: object) -> list[tuple[str, Path, Path]]:
                out_dir = kwargs["out_dir"]
                pid = kwargs["stage_pid"]
                assert isinstance(out_dir, Path)
                tmp_p = out_dir / f".golden_inception_inputs.u8.tmp.{pid}"
                dst_p = out_dir / "golden_inception_inputs.u8"
                tmp_p.write_bytes(b"GOLDEN")
                return [("golden_inception_inputs.u8", tmp_p, dst_p)]

            with (
                mock.patch.object(exp, "export_small_model", side_effect=fake_sm),
                mock.patch.object(exp, "export_inception_and_schedule", side_effect=fake_inc),
                mock.patch.object(exp, "export_golden_vectors", side_effect=fake_golden),
            ):
                rc = exp.main(
                    [
                        "--model-type",
                        "wgs",
                        "--savedmodel",
                        str(sm_dir),
                        "--small-model",
                        str(keras),
                        "--outdir",
                        str(outdir),
                        "--export-golden",
                        "8",
                    ]
                )
            self.assertEqual(rc, 1)
            self.assertEqual(existing_inc.read_bytes(), b"ORIGINAL_WEIGHTS")
            self.assertFalse((outdir / "golden_inception_inputs.u8").exists())
            self.assertEqual([p.name for p in outdir.iterdir()], ["dv110_inception_v3_folded.bin"])

    def test_main_custom_without_small_model_succeeds(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sm_dir = root / "savedmodel"
            sm_dir.mkdir()
            outdir = root / "out"

            def fake_inc(
                savedmodel_dir: Path, weights_out: Path, schedule_out: Path
            ) -> tuple[int, int, int, tuple[int | None, int | None, int | None]]:
                weights_out.write_bytes(b"custom_inc")
                schedule_out.write_text("CONV 1 0 0 2 2 0\n", encoding="utf-8")
                return 94, 10, 4, (None, None, 10)

            with mock.patch.object(exp, "export_inception_and_schedule", side_effect=fake_inc):
                rc = exp.main(
                    [
                        "--model-type",
                        "custom",
                        "--savedmodel",
                        str(sm_dir),
                        "--img-shape",
                        "150x221x10",
                        "--outdir",
                        str(outdir),
                    ]
                )
            self.assertEqual(rc, 0)
            spec = json.loads((outdir / "model_spec.json").read_text(encoding="utf-8"))
            self.assertEqual((spec["img_h"], spec["img_w"], spec["img_c"]), (150, 221, 10))
            self.assertEqual(spec["n_classes"], 4)
            self.assertEqual(spec["sm_in_feats"], 0)
            self.assertEqual(spec["shape_source"], "cli")
            self.assertNotIn("sm_file", spec)

    def test_fold_conv_bn_weights_supports_optional_gamma(self) -> None:
        try:
            import numpy as np
        except ImportError:
            self.skipTest("numpy not installed")
        w = np.array([[[[2.0, -1.0]]]], dtype=np.float32)  # [1, 1, 1, 2]
        beta = np.array([0.5, -0.25], dtype=np.float32)
        mean = np.array([1.0, 2.0], dtype=np.float32)
        var = np.array([4.0, 9.0], dtype=np.float32)
        eps = 0.0

        wf_no_g, bf_no_g = exp.fold_conv_bn_weights(w, beta, mean, var, eps)
        np.testing.assert_allclose(wf_no_g.reshape(-1), [1.0, -1.0 / 3.0], rtol=1e-6)
        np.testing.assert_allclose(bf_no_g, [0.0, -0.25 - 2.0 / 3.0], rtol=1e-6)

        gamma = np.array([3.0, -6.0], dtype=np.float32)
        wf_g, bf_g = exp.fold_conv_bn_weights(w, beta, mean, var, eps, gamma=gamma)
        np.testing.assert_allclose(wf_g.reshape(-1), [3.0, 2.0], rtol=1e-6)
        np.testing.assert_allclose(bf_g, [0.5 - 1.5, -0.25 + 4.0], rtol=1e-6)

    def test_presets_cover_verified_gcs_layouts(self) -> None:
        self.assertEqual(exp.MODEL_PRESETS["pacbio"]["default_shape"], (100, 147, 10))
        self.assertEqual(exp.MODEL_PRESETS["ont"]["default_shape"], (100, 199, 10))
        self.assertIsNone(exp.MODEL_PRESETS["wes"]["smallmodel_rel"])
        self.assertEqual(exp.MODEL_PRESETS["deepsomatic_wgs"]["default_shape"], (200, 221, 7))
        self.assertIn("DeepSomatic/1.10.0", exp.MODEL_PRESETS["deepsomatic_wgs"]["gcs_base"])
        for key, inc_name, sched_name in (
            ("deepsomatic_wgs_tumor_only", "ds110_wgs_to_inception_v3_folded.bin", "ds110_wgs_to_schedule.txt"),
            ("deepsomatic_wes_tumor_only", "ds110_wes_to_inception_v3_folded.bin", "ds110_wes_to_schedule.txt"),
        ):
            preset = exp.MODEL_PRESETS[key]
            self.assertEqual(preset["default_shape"], (100, 221, 8))
            self.assertIsNone(preset["smallmodel_rel"])
            self.assertEqual(preset["inc_out"], inc_name)
            self.assertEqual(preset["sched_out"], sched_name)
            self.assertIn("DeepSomatic/1.10.0", preset["gcs_base"])


if __name__ == "__main__":
    unittest.main()
