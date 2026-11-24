#!/usr/bin/env python3
"""Validate sealed nomics community evidence JSON files.

Checks (fail-closed):
  1. Valid JSON object with a recognized schema (`nomics-doctor/1`,
     `nomics-verify/1`, or `nomics-evidence/1`).
  2. Valid `report_sha256` seal (exact match with `crates/nomics/src/verify/report.rs`).
  3. Explicit release build metadata (`nomics.build_profile == "release"`, unless
     `--allow-debug` is passed; never defaults a missing field to `release`).
  4. Non-empty artifact evidence and exact summary agreement (`artifacts == pass == len > 0`,
     zero failures/missing/empty/unreadable, every artifact `status == "PASS"` with
     matching non-empty `reference` and `nomics` digests and `count > 0`).
  5. Official manifest binding: for `nomics-evidence/1` (and `nomics-verify/1` in
     `manifest` mode), the referenced manifest filename and `manifest_sha256` must match
     a committed `reference/<name>` manifest, `workload.tier` must match its tier stem,
     and the `artifacts` list must cover every artifact digest and count in that manifest.

Usage:
  python3 scripts/check_evidence.py [--allow-debug] [--strict-commit] <file.json> [...]
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

SCHEMAS = {"nomics-doctor/1", "nomics-verify/1", "nomics-evidence/1"}
REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_REFERENCE_DIR = REPO_ROOT / "reference"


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
        nom = item.get("nomics")
        if not isinstance(ref, dict) or not isinstance(nom, dict):
            errors.append(f"artifact {name!r} must include both reference and nomics digests")
            continue
        ref_sha, ref_cnt = ref.get("sha256"), ref.get("count")
        nom_sha, nom_cnt = nom.get("sha256"), nom.get("count")
        if (
            not isinstance(ref_sha, str)
            or len(ref_sha) != 64
            or not isinstance(nom_sha, str)
            or len(nom_sha) != 64
            or not isinstance(ref_cnt, int)
            or not isinstance(nom_cnt, int)
            or ref_cnt <= 0
            or nom_cnt <= 0
        ):
            errors.append(f"artifact {name!r} has invalid or empty digest/count")
            continue
        if ref_sha != nom_sha or ref_cnt != nom_cnt:
            errors.append(f"artifact {name!r} reference and nomics digests/counts disagree")
            continue
        seen[name] = (nom_sha, nom_cnt)

    n = len(artifacts)
    if summary.get("artifacts") != n:
        errors.append(f"summary.artifacts ({summary.get('artifacts')!r}) != len(artifacts) ({n})")
    if summary.get("pass") != n:
        errors.append(f"summary.pass ({summary.get('pass')!r}) != {n}")
    for bad_key in ("fail", "missing", "empty", "unreadable"):
        if summary.get(bad_key) != 0:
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
    errors: list[str] = []
    text = path.read_text(encoding="utf-8")
    ok, seal_info = check_seal(text)
    if not ok:
        errors.append(seal_info)

    try:
        data = json.loads(text)
    except json.JSONDecodeError as exc:
        return errors + [f"invalid JSON: {exc}"]

    if not isinstance(data, dict):
        return errors + ["top-level JSON must be an object"]

    schema = data.get("schema")
    if schema not in SCHEMAS:
        errors.append(f"unrecognized schema {schema!r} (expected one of {sorted(SCHEMAS)})")
        return errors

    nomics_meta = data.get("nomics") or (data.get("tools") or {}).get("nomics") or {}
    if not isinstance(nomics_meta, dict):
        errors.append("nomics metadata object is required")
        nomics_meta = {}

    if schema in {"nomics-evidence/1", "nomics-doctor/1"}:
        build_profile = nomics_meta.get("build_profile")
        allowed_profiles = {"release", "debug"} if allow_debug else {"release"}
        if build_profile not in allowed_profiles:
            errors.append(
                f"nomics.build_profile must be 'release' (got {build_profile!r}; rebuild with --release)"
            )

    if strict_commit:
        commit = str(nomics_meta.get("commit") or "")
        if not commit or commit == "unknown" or commit.endswith("-dirty"):
            errors.append(f"commit must be a clean release SHA, got {commit!r}")

    host = data.get("host") or {}
    if not isinstance(host, dict) or not host.get("arch") or not host.get("cpu"):
        errors.append("host.arch and host.cpu must be populated")

    manifests = load_committed_manifests(reference_dir)

    if schema == "nomics-evidence/1":
        if data.get("verdict") != "PASS":
            errors.append(f"verdict must be PASS for community evidence, got {data.get('verdict')!r}")

        metrics = data.get("metrics") or {}
        wall_s = metrics.get("wall_s") if isinstance(metrics, dict) else None
        if not isinstance(wall_s, (int, float)) or not math.isfinite(wall_s) or wall_s <= 0:
            errors.append(f"metrics.wall_s must be a positive finite number, got {wall_s!r}")

        workload = data.get("workload") or {}
        if not isinstance(workload, dict):
            errors.append("workload object is required")
            workload = {}
        manifest_name = workload.get("manifest")
        manifest_sha = workload.get("manifest_sha256")
        tier = workload.get("tier")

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

        errors.extend(_validate_artifacts_and_summary(data, expected_entries))

    elif schema == "nomics-verify/1":
        if data.get("verdict") != "PASS":
            errors.append(f"verdict must be PASS for community evidence, got {data.get('verdict')!r}")
        expected_entries = None
        if data.get("mode") == "manifest":
            manifest = (data.get("tools") or {}).get("manifest") or {}
            manifest_name = manifest.get("name")
            manifest_sha = manifest.get("sha256")
            if not isinstance(manifest_name, str) or manifest_name not in manifests:
                errors.append(
                    f"tools.manifest.name {manifest_name!r} is not a committed manifest in reference/"
                )
            else:
                committed_sha, expected_entries = manifests[manifest_name]
                if manifest_sha != committed_sha:
                    errors.append(
                        f"tools.manifest.sha256 ({str(manifest_sha)[:12]}...) does not match "
                        f"committed reference/{manifest_name} ({committed_sha[:12]}...)"
                    )
        errors.extend(_validate_artifacts_and_summary(data, expected_entries))

    elif schema == "nomics-doctor/1":
        qsum = (data.get("checks") or {}).get("quality_sum_selfcheck") or {}
        if qsum.get("status") != "PASS":
            errors.append(f"quality_sum_selfcheck did not PASS: {qsum!r}")
        profile = data.get("profile") or {}
        if not isinstance(profile, dict) or not profile.get("id"):
            errors.append("profile.id must be populated")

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
