#!/usr/bin/env python3
"""Upgrade sealed v1 bench/doctor JSON files in place, preserving payload values."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import stat
import tempfile
from pathlib import Path

import check_evidence as evidence

V1_SCHEMAS = {"nomics-evidence/1": evidence.BENCH_SCHEMA, "nomics-doctor/1": evidence.DOCTOR_SCHEMA}
# Both binaries that produced the archived evidence embedded these same bytes.
ARCHIVED_COMMITS = {
    "b4d48b11c4eb4606b4a0be15cc0ba0746838fd64",
    "424e861aa86970b29da6312bde8d841005e852ab",
}
ARCHIVED_DESCRIPTOR = "2df3fdccd07c96ee04020e902e32101b2af25c86229e4a0fafd2076f93182117"
SCHEMA_LINE = re.compile(r'\A\{\n  "schema": "nomics-(?:evidence|doctor)/1",\n')


def migrate(text: str) -> str:
    ok, seal = evidence.check_seal(text)
    if not ok:
        raise ValueError(seal)
    old = evidence.load_record(text)
    if old.get("report_sha256") != seal:
        raise ValueError("seal must match the top-level report_sha256 field")
    schema_line = SCHEMA_LINE.match(text)
    if not schema_line or old["schema"] not in V1_SCHEMAS:
        raise ValueError("expected a canonical nomics bench or doctor v1 record")

    schema = V1_SCHEMAS[old["schema"]]
    bench = schema == evidence.BENCH_SCHEMA
    for key in ("nomics", "host", "profile") + (("workload", "metrics") if bench else ()):
        if not isinstance(old.get(key), dict):
            raise ValueError(f"v1 {key} must be an object")
    workload = old["workload"] if bench else {}
    host = old["host"]
    energy = old["metrics"].get("energy") if bench else None
    energy_class = None
    if energy is not None:
        source = energy.get("source") if isinstance(energy, dict) else None
        if not isinstance(source, str) or source not in evidence.SAMPLER_CLASSES:
            raise ValueError("cannot classify v1 metrics.energy.source")
        energy_class = evidence.SAMPLER_CLASSES[source]

    commit = old["nomics"].get("commit")
    descriptor = (
        ARCHIVED_DESCRIPTOR
        if isinstance(commit, str) and commit in ARCHIVED_COMMITS
        else evidence.MIGRATED
    )
    fields = {
        "schema": schema,
        "pipeline": evidence.PIPELINE,
        "descriptor_sha256": descriptor,
        "reference_identity": workload.get("manifest_sha256"),
        "tier": workload.get("tier"),
        "hardware_class": {
            "chip_model": host.get("gpu") or host.get("cpu"),
            "memory_tier_gib": host.get("memory_gib"),
            "backend": host.get("gpu_backend"),
        },
        "energy_source_class": energy_class,
        "machine_fingerprint": evidence.MIGRATED,
    }
    # Splice the new fields into the old rendering to keep the archived numbers
    # (including their original decimal precision) and artifact payload intact.
    header = json.dumps(fields, indent=2, ensure_ascii=False).removesuffix("\n}")
    rendered = header + ",\n" + text[schema_line.end():]
    if "sha256" not in old["profile"]:
        rendered, count = re.subn(
            r'^  "profile": \{\n', f'  "profile": {{\n    "sha256": "{evidence.MIGRATED}",\n',
            rendered, count=1, flags=re.MULTILINE,
        )
        if count != 1:
            raise ValueError("expected a canonical profile object")

    head, key, tail = rendered.rpartition('"report_sha256": "')
    tail = tail[len(seal):]
    digest = hashlib.sha256((head + key + tail).encode("utf-8")).hexdigest()
    upgraded = head + key + digest + tail
    errors = evidence.validate_text(upgraded)
    if errors:
        raise ValueError("; ".join(errors))
    return upgraded


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", type=Path, nargs="+")
    args = parser.parse_args()
    upgraded = {}
    for path in args.files:
        try:
            upgraded[path] = migrate(path.read_bytes().decode("utf-8"))
        except (OSError, ValueError) as exc:
            parser.exit(1, f"FAIL {path}: {exc}\n")
    for path, text in upgraded.items():
        try:
            with tempfile.TemporaryDirectory(dir=path.parent) as directory:
                staged = Path(directory) / path.name
                staged.write_bytes(text.encode("utf-8"))
                staged.chmod(stat.S_IMODE(path.stat().st_mode))
                staged.replace(path)
        except OSError as exc:
            parser.exit(1, f"FAIL {path}: {exc}\n")
        print(f"MIGRATED  {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
