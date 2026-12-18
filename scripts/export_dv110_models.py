#!/usr/bin/env python3
"""Export official Google DeepVariant 1.10.0 WGS models for `bmb germline --caller deepvariant`.

Reads the public Google DeepVariant 1.10.0 WGS SavedModel and Keras Small Model
(either downloaded directly from Google Cloud Storage via `--download`, or from
local directories/files) and writes the three files expected in `--model-dir`
(`$BMB_DV_MODEL_DIR` or `~/.cache/bmb/models/dv110/`):

1. `small_model_wgs_1.10.0.bin` (2,475,012 bytes)
   Raw little-endian FP32 tensors concatenated in layer order for the 3-layer MLP:
     W0 [70, 750], b0 [750], W1 [750, 750], b1 [750], W2 [750, 3], b2 [3]
   Expected SHA-256:
     c96de283b97c82adde743f381dcabefb89825f2a64c288819a02681c030ba4ac

2. `dv110_inception_v3_folded.bin`
   BatchNorm-folded Conv2D weights + classification head:
     Header:  magic b"DV11" (4 B) + n_conv u32 LE (= 94)
     Per conv layer i in 0..94:
       dims:  (C_out, kH, kW, C_in) as 4 x u32 LE
       W_f:   FP32 LE in OHWI layout [C_out, kH, kW, C_in], folded with
              scale = 1 / sqrt(moving_variance + eps)
       b_f:   FP32 LE [C_out], beta - moving_mean * scale
     Tail:
       fc_W:  FP32 LE [3, 2048] (transposed classification kernel)
       fc_b:  FP32 LE [3]
   Expected SHA-256:
     63d214ba2aa9a1e77c7253751c3f0bf8ead8916d111476286b0aaf81ff1108cb

3. `dv110_schedule.txt`
   Line-oriented SSA execution schedule (tensor 0 = 100x221x7 normalized input):
     CONV    <out> <in> <widx> <sh> <sw> <same:0|1>
     MAXPOOL <out> <in> <kh> <kw> <sh> <sw> <same:0|1>
     AVGPOOL <out> <in> <kh> <kw> <sh> <sw> <same:0|1>
     CONCAT  <out> <n> <in_0> ... <in_{n-1}>
     GAP     <out> <in>
     FC      <out> <in>
   Expected SHA-256:
     76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc

Requirements: Python 3.9+, `numpy`, `h5py`, and `tensorflow` (or run inside the
official `google/deepvariant:1.10.0` or TensorFlow 2 container image).

Example:
  python3 scripts/export_dv110_models.py --download --outdir ~/.cache/bmb/models/dv110
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import struct
import sys
import tempfile
import urllib.request
from pathlib import Path

GCS_BASE = "https://storage.googleapis.com/deepvariant/models/DeepVariant/1.10.0"
GCS_DEEPSOMATIC_BASE = "https://storage.googleapis.com/deepvariant/models/DeepSomatic/1.10.0"
SAVEDMODEL_FILES = [
    "fingerprint.pb",
    "saved_model.pb",
    "variables/variables.index",
    "variables/variables.data-00000-of-00001",
]
SMALLMODEL_REL = "smallmodels/deepvariant.wgs.smallmodel/model.keras"

MODEL_PRESETS = {
    "wgs": {
        "gcs_base": GCS_BASE,
        "savedmodel_rel": "savedmodels/deepvariant.wgs.savedmodel",
        "smallmodel_rel": "smallmodels/deepvariant.wgs.smallmodel/model.keras",
        "default_shape": (100, 221, 7),
        "sm_out": "small_model_wgs_1.10.0.bin",
        "inc_out": "dv110_inception_v3_folded.bin",
        "sched_out": "dv110_schedule.txt",
    },
    "wes": {
        "gcs_base": GCS_BASE,
        "savedmodel_rel": "savedmodels/deepvariant.wes.savedmodel",
        "smallmodel_rel": None,
        "default_shape": (100, 221, 7),
        "sm_out": "small_model_wes_1.10.0.bin",
        "inc_out": "dv110_wes_inception_v3_folded.bin",
        "sched_out": "dv110_wes_schedule.txt",
    },
    "pacbio": {
        "gcs_base": GCS_BASE,
        "savedmodel_rel": "savedmodels/deepvariant.pacbio.savedmodel",
        "smallmodel_rel": "smallmodels/deepvariant.pacbio.smallmodel/model.keras",
        "default_shape": (100, 147, 10),
        "sm_out": "small_model_pacbio_1.10.0.bin",
        "inc_out": "dv110_pacbio_inception_v3_folded.bin",
        "sched_out": "dv110_pacbio_schedule.txt",
    },
    "ont": {
        "gcs_base": GCS_BASE,
        "savedmodel_rel": "savedmodels/deepvariant.ont.savedmodel",
        "smallmodel_rel": "smallmodels/deepvariant.ont.smallmodel/model.keras",
        "default_shape": (100, 199, 10),
        "sm_out": "small_model_ont_1.10.0.bin",
        "inc_out": "dv110_ont_inception_v3_folded.bin",
        "sched_out": "dv110_ont_schedule.txt",
    },
    "deepsomatic_wgs": {
        "gcs_base": GCS_DEEPSOMATIC_BASE,
        "savedmodel_rel": "savedmodels/deepsomatic.wgs.savedmodel",
        "smallmodel_rel": "smallmodels/deepsomatic.wgs.smallmodel/model.keras",
        "default_shape": (200, 221, 7),
        "sm_out": "small_model_deepsomatic_wgs_1.10.0.bin",
        "inc_out": "ds110_wgs_inception_v3_folded.bin",
        "sched_out": "ds110_wgs_schedule.txt",
    },
    "deepsomatic_wgs_tumor_only": {
        "gcs_base": GCS_DEEPSOMATIC_BASE,
        "savedmodel_rel": "savedmodels/deepsomatic.wgs_tumor_only.savedmodel",
        "smallmodel_rel": None,
        "default_shape": (100, 221, 8),
        "sm_out": "small_model_deepsomatic_wgs_to_1.10.0.bin",
        "inc_out": "ds110_wgs_to_inception_v3_folded.bin",
        "sched_out": "ds110_wgs_to_schedule.txt",
    },
    "deepsomatic_wes": {
        "gcs_base": GCS_DEEPSOMATIC_BASE,
        "savedmodel_rel": "savedmodels/deepsomatic.wes.savedmodel",
        "smallmodel_rel": None,
        "default_shape": (200, 221, 7),
        "sm_out": "small_model_deepsomatic_wes_1.10.0.bin",
        "inc_out": "ds110_wes_inception_v3_folded.bin",
        "sched_out": "ds110_wes_schedule.txt",
    },
    "deepsomatic_pacbio": {
        "gcs_base": GCS_DEEPSOMATIC_BASE,
        "savedmodel_rel": "savedmodels/deepsomatic.pacbio.savedmodel",
        "smallmodel_rel": "smallmodels/deepsomatic.pacbio.smallmodel/model.keras",
        "default_shape": (200, 147, 9),
        "sm_out": "small_model_deepsomatic_pacbio_1.10.0.bin",
        "inc_out": "ds110_pacbio_inception_v3_folded.bin",
        "sched_out": "ds110_pacbio_schedule.txt",
    },
    "deepsomatic_ont": {
        "gcs_base": GCS_DEEPSOMATIC_BASE,
        "savedmodel_rel": "savedmodels/deepsomatic.ont.savedmodel",
        "smallmodel_rel": "smallmodels/deepsomatic.ont.smallmodel/model.keras",
        "default_shape": (200, 99, 9),
        "sm_out": "small_model_deepsomatic_ont_1.10.0.bin",
        "inc_out": "ds110_ont_inception_v3_folded.bin",
        "sched_out": "ds110_ont_schedule.txt",
    },
}

EXPECTED_SHA256 = {
    "small_model_wgs_1.10.0.bin": "c96de283b97c82adde743f381dcabefb89825f2a64c288819a02681c030ba4ac",
    "dv110_inception_v3_folded.bin": "63d214ba2aa9a1e77c7253751c3f0bf8ead8916d111476286b0aaf81ff1108cb",
    "dv110_schedule.txt": "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc",
}


def parse_example_info(path: Path) -> dict:
    """Parse a DeepVariant / DeepSomatic `model.example_info.json` metadata file."""
    raw = json.loads(path.read_text(encoding="utf-8"))
    shape = raw.get("shape")
    if not (isinstance(shape, list) and len(shape) == 3 and all(isinstance(v, int) and v > 0 for v in shape)):
        raise ValueError(f"invalid or missing 3D 'shape' in {path}: {shape!r}")
    channels = raw.get("channels", [])
    if channels and (not isinstance(channels, list) or len(channels) != shape[2]):
        raise ValueError(
            f"channel list length ({len(channels) if isinstance(channels, list) else 'non-list'}) "
            f"does not match shape[2]={shape[2]} in {path}"
        )
    return {
        "img_h": shape[0],
        "img_w": shape[1],
        "img_c": shape[2],
        "channels": channels,
        "version": str(raw.get("version", "")),
    }


def build_model_spec(
    *,
    model_type: str,
    img_shape: tuple[int, int, int],
    n_classes: int,
    sm_dims: tuple[int, int, int] | None,
    channels: list[int] | None = None,
    version: str = "",
) -> dict:
    """Build a JSON spec matching Rust's `bmb_gpu::dv::DvModelSpec`."""
    sm_in, sm_h1, sm_h2 = sm_dims if sm_dims is not None else (0, 0, 0)
    return {
        "model_type": model_type,
        "version": version,
        "img_h": int(img_shape[0]),
        "img_w": int(img_shape[1]),
        "img_c": int(img_shape[2]),
        "n_classes": int(n_classes),
        "sm_in_feats": int(sm_in),
        "sm_hidden1": int(sm_h1),
        "sm_hidden2": int(sm_h2),
        "channels": list(channels or []),
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {url} -> {dst}")
    urllib.request.urlretrieve(url, dst)


def download_dv110(work_dir: Path, model_type: str = "wgs") -> tuple[Path, Path | None, Path | None]:
    preset = MODEL_PRESETS[model_type]
    base = preset.get("gcs_base", GCS_BASE)
    sm_dir = work_dir / Path(preset["savedmodel_rel"]).name
    for rel in SAVEDMODEL_FILES:
        url = f"{base}/{preset['savedmodel_rel']}/{rel}"
        download_file(url, sm_dir / rel)
    info_path: Path | None = None
    for info_name in ("model.example_info.json", "example_info.json"):
        try:
            dst = sm_dir / info_name
            download_file(f"{base}/{preset['savedmodel_rel']}/{info_name}", dst)
            info_path = dst
            break
        except Exception:
            if (sm_dir / info_name).exists():
                (sm_dir / info_name).unlink()
    keras_path: Path | None = None
    if preset.get("smallmodel_rel"):
        keras_path = work_dir / "small_model.keras"
        download_file(f"{base}/{preset['smallmodel_rel']}", keras_path)
    return sm_dir, keras_path, info_path


def export_small_model(
    keras_path: Path, out_path: Path, expected_dims: tuple[int, int, int, int] | None = None
) -> tuple[int, int, int, int]:
    """Export a 3-layer Dense Keras Small Model and return `(in_feats, h1, h2, n_classes)`."""
    import io
    import zipfile

    import h5py
    import numpy as np

    keys = [
        "layers/dense/vars/0",
        "layers/dense/vars/1",
        "layers/dense_1/vars/0",
        "layers/dense_1/vars/1",
        "layers/dense_2/vars/0",
        "layers/dense_2/vars/1",
    ]
    with zipfile.ZipFile(keras_path, "r") as zf:
        h5_bytes = zf.read("model.weights.h5")
    with h5py.File(io.BytesIO(h5_bytes), "r") as hf, out_path.open("wb") as out:
        arrs = []
        for key in keys:
            if key not in hf:
                raise RuntimeError(f"missing expected dataset {key!r} in {keras_path}")
            arrs.append(hf[key][()])
        w0, b0, w1, b1, w2, b2 = arrs
        if (
            w0.ndim != 2
            or w1.ndim != 2
            or w2.ndim != 2
            or b0.shape != (w0.shape[1],)
            or w1.shape[0] != w0.shape[1]
            or b1.shape != (w1.shape[1],)
            or w2.shape[0] != w1.shape[1]
            or b2.shape != (w2.shape[1],)
        ):
            raise RuntimeError(
                f"inconsistent small-model layer shapes in {keras_path}: "
                f"{[tuple(a.shape) for a in arrs]}"
            )
        dims = (int(w0.shape[0]), int(w0.shape[1]), int(w1.shape[1]), int(w2.shape[1]))
        if expected_dims is not None and dims != expected_dims:
            raise RuntimeError(
                f"small-model dims mismatch: got {dims}, expected {expected_dims}"
            )
        for arr in arrs:
            out.write(np.ascontiguousarray(arr, dtype="<f4").tobytes())
        return dims


def export_inception_and_schedule(
    savedmodel_dir: Path, weights_out: Path, schedule_out: Path
) -> tuple[int, int, int]:
    """Export folded Conv2D+BN weights + SSA schedule. Returns `(n_conv, ci0, n_classes)`."""
    import numpy as np
    import tensorflow as tf

    m = tf.saved_model.load(str(savedmodel_dir))
    fn = m.signatures["serving_default"]
    gd = fn.graph.as_graph_def()

    all_nodes = list(gd.node)
    for f in gd.library.function:
        all_nodes.extend(f.node_def)

    eps_set = {
        round(n.attr["epsilon"].f, 8)
        for n in all_nodes
        if n.op == "FusedBatchNormV3"
    }
    if len(eps_set) != 1:
        raise RuntimeError(f"expected single BatchNorm epsilon, got {sorted(eps_set)}")
    eps = next(iter(eps_set))

    # Discover all Conv2D + BatchNorm layers in index order and fold into OHWI FP32.
    vmap = {v.name: v.numpy() for v in m.variables}
    conv_indices = []
    for name in vmap:
        if name == "conv2d/kernel:0":
            conv_indices.append(0)
        elif name.startswith("conv2d_") and name.endswith("/kernel:0"):
            idx_s = name[len("conv2d_") : -len("/kernel:0")]
            if idx_s.isdigit():
                conv_indices.append(int(idx_s))
    conv_indices.sort()
    if not conv_indices or conv_indices != list(range(len(conv_indices))):
        raise RuntimeError(f"non-contiguous Conv2D indices in {savedmodel_dir}: {conv_indices[:10]}")
    n_conv = len(conv_indices)

    folded = []
    for i in conv_indices:
        sfx = "" if i == 0 else f"_{i}"
        w = vmap[f"conv2d{sfx}/kernel:0"].astype(np.float64)
        beta = vmap[f"batch_normalization{sfx}/beta:0"].astype(np.float64)
        mean = vmap[f"batch_normalization{sfx}/moving_mean:0"].astype(np.float64)
        var = vmap[f"batch_normalization{sfx}/moving_variance:0"].astype(np.float64)
        scale = 1.0 / np.sqrt(var + eps)
        wf = (w * scale[None, None, None, :]).transpose(3, 0, 1, 2).astype("<f4")
        bf = (beta - mean * scale).astype("<f4")
        folded.append((wf, bf))

    fc_w = vmap["classification/kernel:0"].T.astype("<f4")
    fc_b = vmap["classification/bias:0"].astype("<f4")
    if fc_w.ndim != 2 or fc_b.ndim != 1 or fc_w.shape[0] != fc_b.shape[0]:
        raise RuntimeError(f"unexpected FC head shapes: {fc_w.shape}, {fc_b.shape}")
    n_classes = int(fc_w.shape[0])
    ci0 = int(folded[0][0].shape[3])

    with weights_out.open("wb") as out:
        out.write(struct.pack("<4sI", b"DV11", len(folded)))
        for wf, bf in folded:
            co, kh, kw, ci = wf.shape
            out.write(struct.pack("<4I", co, kh, kw, ci))
            out.write(np.ascontiguousarray(wf).tobytes())
            out.write(np.ascontiguousarray(bf).tobytes())
        out.write(np.ascontiguousarray(fc_w).tobytes())
        out.write(np.ascontiguousarray(fc_b).tobytes())

    # Extract SSA execution schedule from the main Inception-v3 function.
    main_f = next(
        f
        for f in gd.library.function
        if sum(1 for n in f.node_def if n.op == "Conv2D") == n_conv
    )
    in_name = main_f.signature.input_arg[0].name
    alias: dict[str, str] = {}

    def resolve(inp: str) -> str:
        name = inp.split(":")[0]
        while name in alias:
            name = alias[name]
        return name

    schedule = []
    for n in main_f.node_def:
        if n.op in ("Identity", "FusedBatchNormV3", "Relu"):
            alias[n.name] = resolve(n.input[0])
        elif n.op == "Conv2D":
            part = n.name.split("/")[1]
            cidx = 0 if part == "conv2d" else int(part.split("_")[1])
            st = list(n.attr["strides"].list.i)
            pad = n.attr["padding"].s.decode()
            schedule.append(
                {
                    "op": "CONV",
                    "out": n.name,
                    "in": [resolve(n.input[0])],
                    "widx": cidx,
                    "sh": st[1],
                    "sw": st[2],
                    "pad": pad,
                }
            )
        elif n.op in ("MaxPool", "AvgPool"):
            k = list(n.attr["ksize"].list.i)
            st = list(n.attr["strides"].list.i)
            pad = n.attr["padding"].s.decode()
            schedule.append(
                {
                    "op": "MAXPOOL" if n.op == "MaxPool" else "AVGPOOL",
                    "out": n.name,
                    "in": [resolve(n.input[0])],
                    "kh": k[1],
                    "kw": k[2],
                    "sh": st[1],
                    "sw": st[2],
                    "pad": pad,
                }
            )
        elif n.op == "ConcatV2":
            schedule.append(
                {
                    "op": "CONCAT",
                    "out": n.name,
                    "in": [resolve(x) for x in n.input[:-1]],
                }
            )
        elif n.op == "Mean":
            schedule.append({"op": "GAP", "out": n.name, "in": [resolve(n.input[0])]})
        elif n.op == "MatMul":
            schedule.append({"op": "FC", "out": n.name, "in": [resolve(n.input[0])]})

    buf_id = {in_name: 0}
    for s in schedule:
        buf_id[s["out"]] = len(buf_id)

    lines = []
    for s in schedule:
        oid = buf_id[s["out"]]
        iids = [buf_id[x] for x in s["in"]]
        if s["op"] == "CONV":
            lines.append(
                f"CONV {oid} {iids[0]} {s['widx']} {s['sh']} {s['sw']} "
                f"{1 if s['pad'] == 'SAME' else 0}"
            )
        elif s["op"] in ("MAXPOOL", "AVGPOOL"):
            lines.append(
                f"{s['op']} {oid} {iids[0]} {s['kh']} {s['kw']} {s['sh']} {s['sw']} "
                f"{1 if s['pad'] == 'SAME' else 0}"
            )
        elif s["op"] == "CONCAT":
            lines.append(f"CONCAT {oid} {len(iids)} " + " ".join(map(str, iids)))
        else:
            lines.append(f"{s['op']} {oid} {iids[0]}")

    schedule_out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return n_conv, ci0, n_classes


def export_golden_vectors(
    *,
    savedmodel_dir: Path,
    keras_path: Path | None,
    img_shape: tuple[int, int, int],
    sm_in_feats: int | None,
    n_samples: int,
    out_dir: Path,
) -> dict[str, Path]:
    """Run TensorFlow SavedModel (+ optional Keras Small Model) on deterministic inputs
    and save raw binary golden vectors for GPU parity testing."""
    import numpy as np
    import tensorflow as tf

    rng = np.random.default_rng(110)
    h, w, c = img_shape
    imgs_u8 = rng.integers(0, 256, size=(n_samples, h, w, c), dtype=np.uint8)

    m = tf.saved_model.load(str(savedmodel_dir))
    fn = m.signatures["serving_default"]
    _, kw_specs = fn.structured_input_signature
    if len(kw_specs) != 1:
        raise RuntimeError(f"expected single input tensor in serving_default, got {list(kw_specs)}")
    in_key, in_spec = next(iter(kw_specs.items()))
    if in_spec.dtype == tf.float32:
        tf_in = tf.constant((imgs_u8.astype(np.float32) - 128.0) / 128.0, dtype=tf.float32)
    elif in_spec.dtype == tf.uint8:
        tf_in = tf.constant(imgs_u8, dtype=tf.uint8)
    else:
        raise RuntimeError(f"unsupported SavedModel input dtype: {in_spec.dtype}")

    out_dict = fn(**{in_key: tf_in})
    out_key, out_tensor = next(iter(out_dict.items()))
    probs = out_tensor.numpy().astype("<f4")
    # If model returns logits rather than softmax probs, check row sums.
    row_sums = probs.sum(axis=-1)
    if not (np.all(probs >= 0.0) and np.allclose(row_sums, 1.0, atol=1e-3)):
        probs = tf.nn.softmax(tf.constant(probs, dtype=tf.float32), axis=-1).numpy().astype("<f4")
    print(
        f"  GOLDEN inception ({in_key}:{in_spec.dtype.name} -> {out_key}): "
        f"n={n_samples} shape={imgs_u8.shape} probs={probs.shape}"
    )

    written: dict[str, Path] = {}
    in_p = out_dir / "golden_inception_inputs.u8"
    pr_p = out_dir / "golden_inception_probs.f32"
    in_p.write_bytes(np.ascontiguousarray(imgs_u8).tobytes())
    pr_p.write_bytes(np.ascontiguousarray(probs).tobytes())
    written["golden_inception_inputs.u8"] = in_p
    written["golden_inception_probs.f32"] = pr_p

    if keras_path is not None and sm_in_feats is not None and sm_in_feats > 0:
        sm_in = rng.uniform(-2.0, 2.0, size=(n_samples, sm_in_feats)).astype("<f4")
        km = tf.keras.models.load_model(str(keras_path), compile=False)
        sm_probs = km(tf.constant(sm_in, dtype=tf.float32), training=False).numpy().astype("<f4")
        print(f"  GOLDEN small_model: n={n_samples} feats={sm_in_feats} probs={sm_probs.shape}")
        smi_p = out_dir / "golden_sm_inputs.f32"
        smp_p = out_dir / "golden_sm_probs.f32"
        smi_p.write_bytes(np.ascontiguousarray(sm_in).tobytes())
        smp_p.write_bytes(np.ascontiguousarray(sm_probs).tobytes())
        written["golden_sm_inputs.f32"] = smi_p
        written["golden_sm_probs.f32"] = smp_p

    return written


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=(
            "Export Google DeepVariant 1.10.0 (WGS/WES/PacBio/ONT) or DeepSomatic "
            "models for `bmb`."
        )
    )
    ap.add_argument(
        "--model-type",
        choices=[*MODEL_PRESETS.keys(), "custom"],
        default="wgs",
        help="Model preset to export (default: wgs; keeps pinned v0.2.0 WGS filenames and digests)",
    )
    ap.add_argument(
        "--outdir",
        type=Path,
        default=Path.home() / ".cache/bmb/models/dv110",
        help="Destination directory for exported model files (default: ~/.cache/bmb/models/dv110)",
    )
    ap.add_argument(
        "--download",
        action="store_true",
        help="Download official DeepVariant 1.10.0 models for --model-type from Google Cloud Storage",
    )
    ap.add_argument(
        "--savedmodel",
        type=Path,
        help="Path to local SavedModel directory (if not using --download)",
    )
    ap.add_argument(
        "--small-model",
        type=Path,
        help="Optional path to local Small Model .keras file (required for local --model-type wgs)",
    )
    ap.add_argument(
        "--example-info",
        type=Path,
        help="Optional path to model.example_info.json (auto-discovered in --savedmodel if present)",
    )
    ap.add_argument(
        "--write-spec",
        action="store_true",
        help="Write model_spec.json alongside weights (always written for non-wgs model types)",
    )
    ap.add_argument(
        "--skip-digest-check",
        action="store_true",
        help="Skip strict SHA-256 verification against pinned DeepVariant 1.10.0 WGS digests",
    )
    ap.add_argument(
        "--export-golden",
        type=int,
        default=0,
        help="Also run TensorFlow on N deterministic synthetic inputs and write golden_*.{u8,f32} parity files",
    )
    args = ap.parse_args(argv)

    if args.download and args.model_type == "custom":
        ap.error("--download cannot be combined with --model-type custom")
    if not args.download:
        if args.savedmodel is None:
            ap.error("pass either --download or --savedmodel")
        if args.model_type == "wgs" and args.small_model is None:
            ap.error("--model-type wgs without --download requires both --savedmodel and --small-model")

    preset = MODEL_PRESETS.get(
        args.model_type,
        {
            "default_shape": (100, 221, 7),
            "sm_out": "small_model.bin",
            "inc_out": "inception_v3_folded.bin",
            "sched_out": "schedule.txt",
        },
    )

    args.outdir.mkdir(parents=True, exist_ok=True)
    # Stage all outputs in temp files inside outdir, verify digests before
    # atomically replacing any existing installed models.
    pid = os.getpid()
    sm_name = preset["sm_out"]
    inc_name = preset["inc_out"]
    sched_name = preset["sched_out"]
    sm_tmp = args.outdir / f".{sm_name}.tmp.{pid}"
    inc_tmp = args.outdir / f".{inc_name}.tmp.{pid}"
    sched_tmp = args.outdir / f".{sched_name}.tmp.{pid}"
    spec_tmp = args.outdir / f".model_spec.json.tmp.{pid}"
    staged: list[tuple[str, Path, Path]] = []
    try:
        with tempfile.TemporaryDirectory(prefix="bmb_dv110_") as tmp:
            info_path = args.example_info
            if args.download:
                savedmodel_dir, keras_path, dl_info = download_dv110(Path(tmp), args.model_type)
                if info_path is None:
                    info_path = dl_info
            else:
                savedmodel_dir, keras_path = args.savedmodel, args.small_model
                if info_path is None:
                    for cand in ("example_info.json", "model.example_info.json"):
                        p = savedmodel_dir / cand
                        if p.exists():
                            info_path = p
                            break

            sm_dims: tuple[int, int, int] | None = None
            sm_classes: int | None = None
            if keras_path is not None:
                exp_sm = (70, 750, 750, 3) if args.model_type == "wgs" else None
                in_f, h1, h2, sm_cls = export_small_model(keras_path, sm_tmp, exp_sm)
                sm_dims = (in_f, h1, h2)
                sm_classes = sm_cls
                staged.append((sm_name, sm_tmp, args.outdir / sm_name))

            _, ci0, n_classes = export_inception_and_schedule(savedmodel_dir, inc_tmp, sched_tmp)
            staged.append((inc_name, inc_tmp, args.outdir / inc_name))
            staged.append((sched_name, sched_tmp, args.outdir / sched_name))

            if sm_classes is not None and sm_classes != n_classes:
                raise RuntimeError(
                    f"small model output classes ({sm_classes}) != Inception FC classes ({n_classes})"
                )

            if info_path is not None:
                info = parse_example_info(info_path)
                if info["img_c"] != ci0:
                    raise RuntimeError(
                        f"example_info channels ({info['img_c']}) != Conv2D[0] input channels ({ci0})"
                    )
                img_shape = (info["img_h"], info["img_w"], info["img_c"])
                channels = info["channels"]
                version = info["version"]
            else:
                dh, dw, _ = preset["default_shape"]
                img_shape = (dh, dw, ci0)
                channels = []
                version = ""

            if args.write_spec or args.model_type != "wgs":
                spec_obj = build_model_spec(
                    model_type=args.model_type,
                    img_shape=img_shape,
                    n_classes=n_classes,
                    sm_dims=sm_dims,
                    channels=channels,
                    version=version,
                )
                spec_obj["inc_file"] = inc_name
                spec_obj["sched_file"] = sched_name
                if sm_dims is not None:
                    spec_obj["sm_file"] = sm_name
                spec_tmp.write_text(json.dumps(spec_obj, indent=2) + "\n", encoding="utf-8")
                staged.append(("model_spec.json", spec_tmp, args.outdir / "model_spec.json"))

            if args.export_golden > 0:
                export_golden_vectors(
                    savedmodel_dir=savedmodel_dir,
                    keras_path=keras_path,
                    img_shape=img_shape,
                    sm_in_feats=sm_dims[0] if sm_dims is not None else None,
                    n_samples=args.export_golden,
                    out_dir=args.outdir,
                )

        ok = True
        for name, tmp_path, _ in staged:
            actual = sha256_file(tmp_path)
            if args.model_type == "wgs" and name in EXPECTED_SHA256:
                expected = EXPECTED_SHA256[name]
                status = "OK" if actual == expected else "MISMATCH"
                print(f"  {status:8s} {name}: {actual}")
                if actual != expected:
                    ok = False
            else:
                print(f"  EXPORTED {name}: {actual}")
        if args.model_type == "wgs" and not ok and not args.skip_digest_check:
            print(
                "error: exported model digest did not match pinned DeepVariant 1.10.0 WGS SHA-256; "
                "preserving any existing files in outdir",
                file=sys.stderr,
            )
            return 1
        for _, tmp_path, dst_path in staged:
            os.replace(tmp_path, dst_path)
    finally:
        for tmp_path in (sm_tmp, inc_tmp, sched_tmp, spec_tmp):
            if tmp_path.exists():
                tmp_path.unlink()
    print(f"Exported {args.model_type} models to {args.outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
