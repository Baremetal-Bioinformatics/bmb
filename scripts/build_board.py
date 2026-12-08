#!/usr/bin/env python3
"""Build `community/benchmarks.json` and `community/LEADERBOARD.md` from sealed
`community/evidence/*.json` files.

Every evidence file is validated through `scripts/check_evidence.py` first; any
tampered seal or non-PASS verdict aborts the build.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_evidence  # noqa: E402
from reproduction import SMOKE_TIERS, group_key, hardware_classes  # noqa: E402


def apply_provenance(rows: list[dict], provenance: dict) -> None:
    # CI or maintainers record the introducing PR author outside the sealed JSON.
    # A named original limits the owned-hardware exception to the attested pair.
    files = {r["file"]: r for r in rows}
    for name, entry in provenance.items():
        if name not in files or not isinstance(entry, dict) or entry.keys() - {"account", "rerun_of"}:
            raise ValueError(f"invalid benchmark provenance for {name}")
        account = entry.get("account")
        if not isinstance(account, str) or not account.strip() or account != account.strip():
            raise ValueError(f"missing or invalid PR author for {name}")
        original = entry.get("rerun_of")
        if original is not None:
            if (not isinstance(original, str) or original not in files or original == name
                    or group_key(files[name]) != group_key(files[original])):
                raise ValueError(f"invalid rerun_of for {name}")
        files[name].update(account=account, rerun_of=original)
        if original is not None:
            files[name]["provenance_type"] = "maintainer-rerun"


def load_entries(evidence_dir: Path) -> tuple[list[dict], list[dict]]:
    evidence_rows: list[dict] = []
    doctor_rows: list[dict] = []
    for path in sorted(evidence_dir.glob("*.json")):
        text = path.read_bytes().decode("utf-8")
        errs = check_evidence.validate_text(text)
        if errs:
            raise SystemExit(f"FAIL {path}: {'; '.join(errs)}")
        data = check_evidence.load_record(text)
        schema = data["schema"]
        tool_key = "bmb" if schema.startswith("bmb-") else "nomics"
        host = data["host"]
        profile = data["profile"]
        bmb = data[tool_key]
        identity = {
            "pipeline": data["pipeline"],
            "descriptor_sha256": data["descriptor_sha256"],
            "tier": data["tier"],
            "reference_identity": data["reference_identity"],
            "hardware_class": data["hardware_class"],
            "profile_id": profile["id"],
            "profile_sha256": profile["sha256"],
            "energy_source_class": data["energy_source_class"],
        }
        if schema in check_evidence.BENCH_SCHEMAS:
            workload = data["workload"]
            metrics = data["metrics"]
            energy = metrics.get("energy") or {}
            summary = data["summary"]
            evidence_rows.append(
                {
                    "file": path.name,
                    "schema": schema,
                    "created_at": data.get("created_at"),
                    **identity,
                    "account": None,
                    "rerun_of": None,
                    "machine_fingerprint": data["machine_fingerprint"],
                    "artifact_digests": {a["name"]: a[tool_key]["sha256"] for a in data["artifacts"]},
                    "pairs": workload.get("pairs"),
                    "cpu": host.get("cpu"),
                    "arch": host.get("arch"),
                    "cores": host.get("cores"),
                    "memory_gib": host.get("memory_gib"),
                    "gpu": host.get("gpu"),
                    "gpu_backend": host.get("gpu_backend", "none"),
                    "os": host.get("os"),
                    "wall_s": metrics.get("wall_s"),
                    "peak_rss_gb": metrics.get("peak_rss_gb"),
                    "energy_wh": energy.get("wh"),
                    "avg_watts": energy.get("avg_watts"),
                    "energy_source": energy.get("source"),
                    "stages_s": metrics.get("stages_s") or {},
                    "artifacts_pass": summary.get("pass"),
                    "artifacts_total": summary.get("artifacts"),
                    "bmb_version": bmb.get("version"),
                    "bmb_commit": bmb.get("commit"),
                    "build_profile": bmb.get("build_profile"),
                    "report_sha256": data.get("report_sha256"),
                }
            )
        else:
            bench = data["checks"].get("micro_bench") or {}
            doctor_rows.append(
                {
                    "file": path.name,
                    "schema": schema,
                    "created_at": data.get("created_at"),
                    **identity,
                    "cpu": host.get("cpu"),
                    "arch": host.get("arch"),
                    "cores": host.get("cores"),
                    "memory_gib": host.get("memory_gib"),
                    "gpu": host.get("gpu"),
                    "gpu_backend": host.get("gpu_backend", "none"),
                    "os": host.get("os"),
                    "cpu_sum_gib_s": bench.get("cpu_sum_gib_s"),
                    "gpu_sum_gib_s": bench.get("gpu_sum_gib_s"),
                    "report_sha256": data.get("report_sha256"),
                }
            )
    evidence_rows.sort(key=lambda r: (str(r["pipeline"]), str(r["tier"]), float(r["wall_s"] or 1e18)))
    doctor_rows.sort(key=lambda r: (str(r["gpu_backend"]), -(r["memory_gib"] or 0)))
    return evidence_rows, doctor_rows


def by_pipeline(evidence_rows: list[dict]) -> dict[str, list[dict]]:
    grouped: dict[str, list[dict]] = {}
    for row in evidence_rows:
        grouped.setdefault(row["pipeline"], []).append(row)
    return grouped


def make_board(evidence_rows: list[dict], doctor_rows: list[dict]) -> dict:
    pipelines = {}
    for pipeline, rows in by_pipeline(evidence_rows).items():
        pipelines[pipeline] = {
            "benchmarks": [{k: v for k, v in row.items() if k != "artifact_digests"} for row in rows],
            "hardware_classes": hardware_classes(rows),
        }
    return {"schema": "bmb-board/2", "pipelines": pipelines, "probes": doctor_rows}


def render_markdown(board: dict) -> str:
    doctor_rows = board["probes"]
    lines = [
        "# Community Hardware Leaderboard",
        "",
        "Generated automatically by `scripts/build_board.py` from SHA-256-sealed",
        "`community/evidence/*.json` files. Every row passed `scripts/check_evidence.py`.",
        "Ranked levels are gated and reproduced. Counts show independent results (one for a singleton).",
        "",
    ]
    if not board["pipelines"]:
        lines.extend(["## Pipeline Benchmarks", "", "_No gated benchmark evidence files yet._"])
    for pipeline, section in board["pipelines"].items():
        rows = section["benchmarks"]
        classes = {name: group for group in section["hardware_classes"] for name in group["members"]}
        lines.extend(
            [
                f"## Pipeline Benchmarks (`{pipeline}`)",
                "",
                "| Tier | Machine | Backend | RAM | Profile | Wall (s) | Peak RSS | Energy | Gate | Class level | Seal |",
                "|---|---|---|---:|---|---:|---:|---:|---|---|---|",
            ]
        )
        for r in rows:
            rss = f"{r['peak_rss_gb']:.2f} GB" if r["peak_rss_gb"] is not None else "—"
            energy_str = (
                f"{r['energy_wh']:.3f} Wh ({r['avg_watts']:.0f} W, {r['energy_source_class']})"
                if r.get("energy_wh") is not None and r.get("avg_watts") is not None
                else "—"
            )
            gate = f"{r['artifacts_pass']}/{r['artifacts_total']} PASS"
            level = "smoke test, unranked"
            if r["file"] in classes:
                group = classes[r["file"]]
                level = f"{group['level']} (n={group['n']})"
                reasons = group["disagreements"].get(r["file"])
                if reasons:
                    level += f" (disagrees: {', '.join(reasons)})"
            if r.get("provenance_type") == "maintainer-rerun":
                level += " (maintainer-rerun)"
            seal = f"`{str(r['report_sha256'])[:10]}`"
            machine = r["gpu"] or r["cpu"]
            lines.append(
                f"| `{r['tier']}` | {machine} | `{r['gpu_backend']}` | {r['memory_gib']} GiB | "
                f"`{r['profile_id']}` | {r['wall_s']:.2f} | {rss} | {energy_str} | {gate} | {level} | {seal} |"
            )
        lines.append("")

    lines.extend(["## Hardware Probes", ""])
    if not doctor_rows:
        lines.append("_No hardware probe files yet._")
    else:
        lines.extend(
            [
                "| CPU | GPU | Backend | RAM | OS | Profile | Zero-Copy GPU | Seal |",
                "|---|---|---|---:|---|---|---:|---|",
            ]
        )
        for r in doctor_rows:
            gpu_bw = f"{r['gpu_sum_gib_s']:.1f} GiB/s" if r["gpu_sum_gib_s"] else "—"
            seal = f"`{str(r['report_sha256'])[:10]}`"
            lines.append(
                f"| {r['cpu']} | {r['gpu'] or '—'} | `{r['gpu_backend']}` | {r['memory_gib']} GiB | "
                f"{r['os']} | `{r['profile_id']}` | {gpu_bw} | {seal} |"
            )
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str]) -> int:
    check_mode = "--check" in argv
    repo = Path(__file__).resolve().parent.parent
    community = repo / "community"
    evidence_dir = community / "evidence"
    evidence_dir.mkdir(parents=True, exist_ok=True)

    evidence_rows, doctor_rows = load_entries(evidence_dir)
    provenance = community / "provenance.json"
    try:
        apply_provenance(evidence_rows, check_evidence.load_record(provenance.read_text(encoding="utf-8")))
    except ValueError as exc:
        raise SystemExit(f"FAIL {provenance}: {exc}") from exc
    board = make_board(evidence_rows, doctor_rows)
    board_json = json.dumps(board, indent=2) + "\n"
    board_md = render_markdown(board)

    json_path = community / "benchmarks.json"
    md_path = community / "LEADERBOARD.md"

    if check_mode:
        ok = True
        for path, expected in [(json_path, board_json), (md_path, board_md)]:
            actual = path.read_text(encoding="utf-8") if path.exists() else None
            if actual != expected:
                print(f"OUT OF DATE: {path} (run `python3 scripts/build_board.py`)", file=sys.stderr)
                ok = False
        return 0 if ok else 1

    json_path.write_text(board_json, encoding="utf-8")
    md_path.write_text(board_md, encoding="utf-8")
    print(
        f"wrote {json_path.relative_to(repo)} and {md_path.relative_to(repo)} "
        f"({len(evidence_rows)} benchmark(s), {len(doctor_rows)} probe(s))"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
