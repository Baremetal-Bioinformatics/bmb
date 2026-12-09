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
import os
import struct
import sys
import tempfile
import urllib.request
from pathlib import Path

GCS_BASE = "https://storage.googleapis.com/deepvariant/models/DeepVariant/1.10.0"
SAVEDMODEL_FILES = [
    "fingerprint.pb",
    "saved_model.pb",
    "variables/variables.index",
    "variables/variables.data-00000-of-00001",
]
SMALLMODEL_REL = "smallmodels/deepvariant.wgs.smallmodel/model.keras"

EXPECTED_SHA256 = {
    "small_model_wgs_1.10.0.bin": "c96de283b97c82adde743f381dcabefb89825f2a64c288819a02681c030ba4ac",
    "dv110_inception_v3_folded.bin": "63d214ba2aa9a1e77c7253751c3f0bf8ead8916d111476286b0aaf81ff1108cb",
    "dv110_schedule.txt": "76ff67c2d213b2e89e548d1d4ce4e91848e8d83ab91a161a701343ba3039c2bc",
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


def download_dv110(work_dir: Path) -> tuple[Path, Path]:
    sm_dir = work_dir / "deepvariant.wgs.savedmodel"
    for rel in SAVEDMODEL_FILES:
        url = f"{GCS_BASE}/savedmodels/deepvariant.wgs.savedmodel/{rel}"
        download_file(url, sm_dir / rel)
    keras_path = work_dir / "small_model.keras"
    download_file(f"{GCS_BASE}/{SMALLMODEL_REL}", keras_path)
    return sm_dir, keras_path


def export_small_model(keras_path: Path, out_path: Path) -> None:
    import io
    import zipfile

    import h5py
    import numpy as np

    expected = [
        ("layers/dense/vars/0", (70, 750)),
        ("layers/dense/vars/1", (750,)),
        ("layers/dense_1/vars/0", (750, 750)),
        ("layers/dense_1/vars/1", (750,)),
        ("layers/dense_2/vars/0", (750, 3)),
        ("layers/dense_2/vars/1", (3,)),
    ]
    with zipfile.ZipFile(keras_path, "r") as zf:
        h5_bytes = zf.read("model.weights.h5")
    with h5py.File(io.BytesIO(h5_bytes), "r") as hf, out_path.open("wb") as out:
        for key, shape in expected:
            if key not in hf:
                raise RuntimeError(f"missing expected dataset {key!r} in {keras_path}")
            arr = hf[key][()]
            if tuple(arr.shape) != shape:
                raise RuntimeError(
                    f"dataset {key!r} shape mismatch: got {arr.shape}, expected {shape}"
                )
            out.write(np.ascontiguousarray(arr, dtype="<f4").tobytes())


def export_inception_and_schedule(
    savedmodel_dir: Path, weights_out: Path, schedule_out: Path
) -> None:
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

    # Fold Conv2D + BatchNorm weights into OHWI FP32.
    vmap = {v.name: v.numpy() for v in m.variables}
    folded = []
    for i in range(94):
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
    if fc_w.shape != (3, 2048) or fc_b.shape != (3,):
        raise RuntimeError(f"unexpected FC head shapes: {fc_w.shape}, {fc_b.shape}")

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
        if sum(1 for n in f.node_def if n.op == "Conv2D") == 94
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


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Export Google DeepVariant 1.10.0 WGS models for `bmb germline --caller deepvariant`."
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
        help="Download official DeepVariant 1.10.0 WGS models from Google Cloud Storage",
    )
    ap.add_argument(
        "--savedmodel",
        type=Path,
        help="Path to local deepvariant.wgs.savedmodel directory (if not using --download)",
    )
    ap.add_argument(
        "--small-model",
        type=Path,
        help="Path to local DeepVariant 1.10.0 WGS small model .keras file (if not using --download)",
    )
    ap.add_argument(
        "--skip-digest-check",
        action="store_true",
        help="Skip strict SHA-256 verification against the pinned DeepVariant 1.10.0 WGS digests",
    )
    args = ap.parse_args()

    if not args.download and (args.savedmodel is None or args.small_model is None):
        ap.error("pass either --download or both --savedmodel and --small-model")

    args.outdir.mkdir(parents=True, exist_ok=True)
    # Stage all outputs in temp files inside outdir, verify digests before
    # atomically replacing any existing installed models.
    pid = os.getpid()
    sm_tmp = args.outdir / f".small_model_wgs_1.10.0.bin.tmp.{pid}"
    inc_tmp = args.outdir / f".dv110_inception_v3_folded.bin.tmp.{pid}"
    sched_tmp = args.outdir / f".dv110_schedule.txt.tmp.{pid}"
    staged = [
        ("small_model_wgs_1.10.0.bin", sm_tmp, args.outdir / "small_model_wgs_1.10.0.bin"),
        ("dv110_inception_v3_folded.bin", inc_tmp, args.outdir / "dv110_inception_v3_folded.bin"),
        ("dv110_schedule.txt", sched_tmp, args.outdir / "dv110_schedule.txt"),
    ]
    try:
        with tempfile.TemporaryDirectory(prefix="bmb_dv110_") as tmp:
            if args.download:
                savedmodel_dir, keras_path = download_dv110(Path(tmp))
            else:
                savedmodel_dir, keras_path = args.savedmodel, args.small_model

            export_small_model(keras_path, sm_tmp)
            export_inception_and_schedule(savedmodel_dir, inc_tmp, sched_tmp)

        ok = True
        for name, tmp_path, _ in staged:
            expected = EXPECTED_SHA256[name]
            actual = sha256_file(tmp_path)
            status = "OK" if actual == expected else "MISMATCH"
            print(f"  {status:8s} {name}: {actual}")
            if actual != expected:
                ok = False
        if not ok and not args.skip_digest_check:
            print(
                "error: exported model digest did not match pinned DeepVariant 1.10.0 WGS SHA-256; "
                "preserving any existing files in outdir",
                file=sys.stderr,
            )
            return 1
        for _, tmp_path, dst_path in staged:
            os.replace(tmp_path, dst_path)
    finally:
        for _, tmp_path, _ in staged:
            if tmp_path.exists():
                tmp_path.unlink()
    print(f"Exported DeepVariant 1.10.0 WGS models to {args.outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
