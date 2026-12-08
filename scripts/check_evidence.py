#!/usr/bin/env python3
"""Validate sealed bmb community evidence JSON files.

Checks (fail-closed):
  1. Valid JSON object with the required v2 identity fields and a recognized
     schema (`bmb-doctor/2` or `bmb-evidence/2`).
  2. Valid `report_sha256` seal (exact match with `crates/bmb/src/verify/report.rs`).
  3. Explicit release build metadata (`bmb.build_profile == "release"`, unless
     `--allow-debug` is passed; never defaults a missing field to `release`).
  4. Non-empty artifact evidence and exact summary agreement (`artifacts == pass == len > 0`,
     zero failures/missing/empty/unreadable, every artifact `status == "PASS"` with
     matching non-empty `reference` and `bmb` digests and `count > 0`).
  5. Official manifest binding: for `bmb-evidence/2`,
     the referenced manifest filename and `manifest_sha256` must match
     a committed `reference/<name>` manifest, `workload.tier` must match its tier stem,
     and the `artifacts` list must cover every artifact digest and count in that manifest.

Usage:
  python3 scripts/check_evidence.py [--allow-debug] [--strict-commit] <file.json> [...]
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from pathlib import Path

BENCH_SCHEMA = "bmb-evidence/2"
DOCTOR_SCHEMA = "bmb-doctor/2"
BENCH_SCHEMAS = (BENCH_SCHEMA, "nomics-evidence/2")
DOCTOR_SCHEMAS = (DOCTOR_SCHEMA, "nomics-doctor/2")
PIPELINE = "sarek-3.10.0-germline"
MIGRATED = "migrated-from-v1"
ENERGY_CLASSES = ("wall-meter", "soc-telemetry", "package-telemetry", "gpu-only")
SAMPLER_CLASSES = {
    "macos:powermetrics": "soc-telemetry",
    "linux:rapl": "package-telemetry",
    "linux:nvidia-smi+rapl": "package-telemetry",
    "linux:amdgpu-hwmon+rapl": "package-telemetry",
    "linux:nvidia-smi": "gpu-only",
    "linux:amdgpu-hwmon": "gpu-only",
}
ENERGY_SOURCE_CLASSES = {**SAMPLER_CLASSES, "external wall meter": "wall-meter"}
REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_REFERENCE_DIR = REPO_ROOT / "reference"
SHA256 = re.compile(r"[0-9a-f]{64}")


def is_sha256(value: object) -> bool:
    return isinstance(value, str) and SHA256.fullmatch(value) is not None


def nonempty_string(value: object) -> bool:
    return isinstance(value, str) and bool(value.strip())


def finite_number(value: object) -> bool:
    try:
        return type(value) in (int, float) and math.isfinite(value)
    except OverflowError:
        return False


def _validate_energy_measurement(
    energy: dict, source_class: object, field: str, source_classes: dict[str, str],
) -> list[str]:
    errors = []
    source = energy.get("source")
    if not isinstance(source, str) or source not in source_classes:
        errors.append(f"{field}.source must be a known energy source")
    elif source_class != source_classes[source]:
        errors.append(f"energy_source_class must match {field}.source")
    for key in ("wh", "avg_watts"):
        value = energy.get(key)
        if not finite_number(value) or value < 0:
            errors.append(f"{field}.{key} must be a non-negative finite number")
    return errors


def load_record(text: str) -> dict:
    def unique_fields(pairs: list[tuple[str, object]]) -> dict:
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError(f"duplicate field {key!r}")
            obj[key] = value
        return obj

    def invalid_constant(value: str) -> None:
        raise ValueError(f"invalid JSON number {value}")

    data = json.loads(text, object_pairs_hook=unique_fields, parse_constant=invalid_constant)
    if not isinstance(data, dict):
        raise ValueError("top-level JSON must be an object")
    return data


def _validate_identity(data: dict, host: dict, bench: bool) -> list[str]:
    errors = []
    if data.get("pipeline") != PIPELINE:
        errors.append(f"pipeline must be {PIPELINE!r}")
    descriptor = data.get("descriptor_sha256")
    if not is_sha256(descriptor) and descriptor != MIGRATED:
        errors.append("descriptor_sha256 must be a lowercase SHA-256 or migrated-from-v1")

    for key, check in (("tier", nonempty_string), ("reference_identity", is_sha256)):
        if key not in data or (not check(data[key]) if bench else data[key] is not None):
            errors.append(f"{key} must identify the benchmark workload, or be null for a probe")

    hardware = data.get("hardware_class")
    if not isinstance(hardware, dict):
        errors.append("hardware_class must be an object")
    else:
        chip = hardware.get("chip_model")
        memory = hardware.get("memory_tier_gib")
        backend = hardware.get("backend")
        if not nonempty_string(chip) or chip != (host.get("gpu") or host.get("cpu")):
            errors.append("hardware_class.chip_model must match the host GPU or CPU model")
        if type(memory) is not int or memory <= 0 or memory != host.get("memory_gib"):
            errors.append("hardware_class.memory_tier_gib must match host.memory_gib")
        if backend not in ("none", "metal", "cuda", "hip") or backend != host.get("gpu_backend"):
            errors.append("hardware_class.backend must match host.gpu_backend")

    profile = data.get("profile")
    if not isinstance(profile, dict):
        errors.append("profile must be an object")
    else:
        if not nonempty_string(profile.get("id")):
            errors.append("profile.id must be a non-empty string")
        sha = profile.get("sha256")
        if not is_sha256(sha) and sha != MIGRATED:
            errors.append("profile.sha256 must be a lowercase SHA-256 or migrated-from-v1")

    fingerprint = data.get("machine_fingerprint")
    if not is_sha256(fingerprint) and fingerprint not in (MIGRATED, "unavailable"):
        errors.append("machine_fingerprint must be a lowercase SHA-256, migrated-from-v1, or unavailable")

    source_class = data.get("energy_source_class")
    if "energy_source_class" not in data or (
        source_class is not None and (not bench or source_class not in ENERGY_CLASSES)
    ):
        errors.append("energy_source_class must be a known class for measured energy, or null")
    return errors


def check_seal(text: str) -> tuple[bool, str]:
    key = '"report_sha256": "'
    idx = text.rfind(key)
    if idx < 0:
        return False, "missing report_sha256 field"
    start = idx + len(key)
    end = text.find('"', start)
    if end < 0:
        return False, "unterminated report_sha256 field"
    claimed = text[start:end]
    blank = text[:start] + text[end:]
    actual = hashlib.sha256(blank.encode("utf-8")).hexdigest()
    if claimed != actual:
        return False, f"seal mismatch (claimed {claimed[:12]}..., computed {actual[:12]}...)"
    return True, actual


def load_committed_manifests(
    reference_dir: Path = DEFAULT_REFERENCE_DIR,
) -> dict[str, tuple[str, dict[str, tuple[str, int]]]]:
    """Return `{filename: (file_sha256, {artifact_name: (sha256, count)})}`."""
    out: dict[str, tuple[str, dict[str, tuple[str, int]]]] = {}
    if not reference_dir.is_dir():
        return out
    for path in sorted(reference_dir.glob("*.digest.tsv")):
        raw = path.read_bytes()
        file_sha = hashlib.sha256(raw).hexdigest()
        entries: dict[str, tuple[str, int]] = {}
        for raw_line in raw.decode("utf-8").splitlines():
            line = raw_line.strip()
            if not line or line.startswith("#") or line.startswith("artifact\t"):
                continue
            cols = line.split("\t")
            if len(cols) >= 3:
                entries[cols[0]] = (cols[1], int(cols[2]))
        out[path.name] = (file_sha, entries)
    return out


def _validate_artifacts_and_summary(
    data: dict,
    expected_manifest: dict[str, tuple[str, int]] | None,
    tool_key: str = "bmb",
) -> list[str]:
    errors: list[str] = []
    artifacts = data.get("artifacts")
    summary = data.get("summary")

    if not isinstance(artifacts, list) or len(artifacts) == 0:
        errors.append("artifacts must be a non-empty list")
        return errors
    if not isinstance(summary, dict):
        errors.append("summary object is required")
        return errors

    seen: dict[str, tuple[str, int]] = {}
    for i, item in enumerate(artifacts):
        if not isinstance(item, dict):
            errors.append(f"artifacts[{i}] must be an object")
            continue
        name = item.get("name")
        if not isinstance(name, str) or not name:
            errors.append(f"artifacts[{i}].name must be a non-empty string")
            continue
        if name in seen:
            errors.append(f"duplicate artifact entry {name!r}")
            continue
        if item.get("status") != "PASS":
            errors.append(f"artifact {name!r} status is {item.get('status')!r}, expected 'PASS'")
            continue
        ref = item.get("reference")
        nom = item.get(tool_key)
        if not isinstance(ref, dict) or not isinstance(nom, dict):
            errors.append(f"artifact {name!r} must include both reference and {tool_key} digests")
            continue
        ref_sha, ref_cnt = ref.get("sha256"), ref.get("count")
        nom_sha, nom_cnt = nom.get("sha256"), nom.get("count")
        if (
            not is_sha256(ref_sha)
            or not is_sha256(nom_sha)
            or type(ref_cnt) is not int
            or type(nom_cnt) is not int
            or ref_cnt <= 0
            or nom_cnt <= 0
        ):
            errors.append(f"artifact {name!r} has invalid or empty digest/count")
            continue
        if ref_sha != nom_sha or ref_cnt != nom_cnt:
            errors.append(f"artifact {name!r} reference and bmb digests/counts disagree")
            continue
        seen[name] = (nom_sha, nom_cnt)

    n = len(artifacts)
    if type(summary.get("artifacts")) is not int or summary["artifacts"] != n:
        errors.append(f"summary.artifacts ({summary.get('artifacts')!r}) != len(artifacts) ({n})")
    if type(summary.get("pass")) is not int or summary["pass"] != n:
        errors.append(f"summary.pass ({summary.get('pass')!r}) != {n}")
    for bad_key in ("fail", "missing", "empty", "unreadable"):
        if type(summary.get(bad_key)) is not int or summary[bad_key] != 0:
            errors.append(f"summary.{bad_key} must be 0, got {summary.get(bad_key)!r}")

    if expected_manifest is not None:
        missing = sorted(set(expected_manifest) - set(seen))
        extra = sorted(set(seen) - set(expected_manifest))
        if missing:
            errors.append(
                f"artifacts missing {len(missing)} manifest entries (e.g. {missing[0]!r})"
            )
        if extra:
            errors.append(
                f"artifacts include {len(extra)} entries not in committed manifest (e.g. {extra[0]!r})"
            )
        for name, (exp_sha, exp_cnt) in expected_manifest.items():
            got = seen.get(name)
            if got is not None and got != (exp_sha, exp_cnt):
                errors.append(
                    f"artifact {name!r} does not match committed manifest "
                    f"(expected {exp_sha[:12]}.../{exp_cnt}, got {got[0][:12]}.../{got[1]})"
                )

    return errors


def validate_file(
    path: Path,
    *,
    allow_debug: bool = False,
    strict_commit: bool = False,
    reference_dir: Path = DEFAULT_REFERENCE_DIR,
) -> list[str]:
    try:
        text = path.read_bytes().decode("utf-8")
    except (OSError, UnicodeError) as exc:
        return [str(exc)]
    return validate_text(text, allow_debug=allow_debug, strict_commit=strict_commit, reference_dir=reference_dir)


def validate_text(
    text: str,
    *,
    allow_debug: bool = False,
    strict_commit: bool = False,
    reference_dir: Path = DEFAULT_REFERENCE_DIR,
) -> list[str]:
    errors: list[str] = []
    ok, seal_info = check_seal(text)
    if not ok:
        errors.append(seal_info)

    try:
        data = load_record(text)
    except ValueError as exc:
        return errors + [f"invalid JSON: {exc}"]

    if ok and data.get("report_sha256") != seal_info:
        errors.append("seal must match the top-level report_sha256 field")

    schema = data.get("schema")
    if schema not in BENCH_SCHEMAS + DOCTOR_SCHEMAS:
        errors.append(f"unrecognized schema {schema!r} (expected {BENCH_SCHEMA} or {DOCTOR_SCHEMA})")
        return errors

    is_bench = schema in BENCH_SCHEMAS
    tool_key = "bmb" if schema.startswith("bmb-") else "nomics"
    bmb_meta = data.get(tool_key)
    if not isinstance(bmb_meta, dict):
        errors.append(f"{tool_key} metadata object is required")
        bmb_meta = {}

    build_profile = bmb_meta.get("build_profile")
    allowed_profiles = ("release", "debug") if allow_debug else ("release",)
    if build_profile not in allowed_profiles:
        errors.append(
            f"bmb.build_profile must be 'release' (got {build_profile!r}; rebuild with --release)"
        )

    if strict_commit:
        commit = bmb_meta.get("commit")
        if not nonempty_string(commit) or commit == "unknown" or commit.endswith("-dirty"):
            errors.append(f"commit must be a clean release SHA, got {commit!r}")

    host = data.get("host")
    if not isinstance(host, dict):
        host = {}
    if not nonempty_string(host.get("arch")) or not nonempty_string(host.get("cpu")):
        errors.append("host.arch and host.cpu must be populated")
    if type(host.get("memory_gib")) is not int or host["memory_gib"] <= 0:
        errors.append("host.memory_gib must be a positive integer")
    if host.get("gpu") is not None and not nonempty_string(host["gpu"]):
        errors.append("host.gpu must be a non-empty string or null")

    errors.extend(_validate_identity(data, host, is_bench))
    if is_bench:
        manifests = load_committed_manifests(reference_dir)
        if data.get("verdict") != "PASS":
            errors.append(f"verdict must be PASS for community evidence, got {data.get('verdict')!r}")

        metrics = data.get("metrics")
        if not isinstance(metrics, dict):
            errors.append("metrics object is required")
            metrics = {}
        wall_s = metrics.get("wall_s")
        if not finite_number(wall_s) or wall_s <= 0:
            errors.append(f"metrics.wall_s must be a positive finite number, got {wall_s!r}")
        rss = metrics.get("peak_rss_gb")
        if rss is not None and (not finite_number(rss) or rss < 0):
            errors.append("metrics.peak_rss_gb must be a non-negative finite number or null")

        energy = metrics.get("energy")
        source_class = data.get("energy_source_class")
        if "energy" not in metrics or (energy is not None and not isinstance(energy, dict)):
            errors.append("metrics.energy must be an object or null")
        elif energy is None:
            if source_class is not None:
                errors.append("energy_source_class must be null when metrics.energy is null")
        else:
            errors.extend(_validate_energy_measurement(
                energy, source_class, "metrics.energy", ENERGY_SOURCE_CLASSES,
            ))
            if source_class == "wall-meter" and energy.get("attached") != "user":
                errors.append("metrics.energy.attached must be 'user' for wall-meter energy")
            if "telemetry" in energy:
                telemetry = energy["telemetry"]
                if source_class != "wall-meter" or not isinstance(telemetry, dict):
                    errors.append("metrics.energy.telemetry must be an object under wall-meter energy")
                else:
                    errors.extend(_validate_energy_measurement(
                        telemetry, telemetry.get("energy_source_class"),
                        "metrics.energy.telemetry", SAMPLER_CLASSES,
                    ))

        workload = data.get("workload")
        if not isinstance(workload, dict):
            errors.append("workload object is required")
            workload = {}
        manifest_name = workload.get("manifest")
        manifest_sha = workload.get("manifest_sha256")
        tier = workload.get("tier")
        if data.get("reference_identity") != manifest_sha:
            errors.append("reference_identity must match workload.manifest_sha256")
        if data.get("tier") != tier:
            errors.append("tier must match workload.tier")

        expected_entries = None
        if not isinstance(manifest_name, str) or manifest_name not in manifests:
            errors.append(
                f"workload.manifest {manifest_name!r} is not a committed manifest in reference/"
            )
        else:
            committed_sha, expected_entries = manifests[manifest_name]
            expected_tier = manifest_name.removesuffix(".digest.tsv")
            if tier != expected_tier:
                errors.append(
                    f"workload.tier {tier!r} does not match committed manifest tier {expected_tier!r}"
                )
            if manifest_sha != committed_sha:
                errors.append(
                    f"workload.manifest_sha256 ({str(manifest_sha)[:12]}...) does not match "
                    f"committed reference/{manifest_name} ({committed_sha[:12]}...)"
                )

        errors.extend(_validate_artifacts_and_summary(data, expected_entries, tool_key=tool_key))

    else:
        checks = data.get("checks")
        checks = checks if isinstance(checks, dict) else {}
        qsum = checks.get("quality_sum_selfcheck")
        if not isinstance(qsum, dict) or qsum.get("status") != "PASS":
            errors.append(f"quality_sum_selfcheck did not PASS: {qsum!r}")
        micro = checks.get("micro_bench")
        if micro is not None:
            if not isinstance(micro, dict):
                errors.append("checks.micro_bench must be an object or null")
            else:
                for key in ("gpu_sum_gib_s", "cpu_sum_gib_s"):
                    value = micro.get(key)
                    if value is not None and (not finite_number(value) or value < 0):
                        errors.append(f"checks.micro_bench.{key} must be a non-negative finite number or null")

    return errors


def main(argv: list[str]) -> int:
    allow_debug = False
    strict_commit = False
    paths: list[str] = []
    for arg in argv:
        if arg == "--allow-debug":
            allow_debug = True
        elif arg == "--strict-commit":
            strict_commit = True
        else:
            paths.append(arg)
    if not paths:
        print(
            "usage: check_evidence.py [--allow-debug] [--strict-commit] <file.json> [...]",
            file=sys.stderr,
        )
        return 2
    failed = 0
    for arg in paths:
        p = Path(arg)
        errs = validate_file(p, allow_debug=allow_debug, strict_commit=strict_commit)
        if errs:
            failed += 1
            print(f"FAIL  {p}: {'; '.join(errs)}", file=sys.stderr)
        else:
            print(f"PASS  {p}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
