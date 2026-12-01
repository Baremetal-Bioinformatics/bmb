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


# Tiers whose manifest nomics generates itself rather than a reference run:
# a pass shows the install works but is not gated evidence (docs/evidence-levels.md).
SMOKE_TIERS = {"quick-synthetic-v1"}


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
        host = data["host"]
        profile = data["profile"]
        nomics = data["nomics"]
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
        if schema == check_evidence.BENCH_SCHEMA:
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
                    "nomics_version": nomics.get("version"),
                    "nomics_commit": nomics.get("commit"),
                    "build_profile": nomics.get("build_profile"),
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


def render_markdown(evidence_rows: list[dict], doctor_rows: list[dict]) -> str:
    lines = [
        "# Community Hardware Leaderboard",
        "",
        "Generated automatically by `scripts/build_board.py` from SHA-256-sealed",
        "`community/evidence/*.json` files. Every row passed `scripts/check_evidence.py`.",
        "",
    ]
    if not evidence_rows:
        lines.extend(["## Pipeline Benchmarks", "", "_No gated benchmark evidence files yet._"])
    for pipeline, rows in by_pipeline(evidence_rows).items():
        lines.extend(
            [
                f"## Pipeline Benchmarks (`{pipeline}`)",
                "",
                "| Tier | Machine | Backend | RAM | Profile | Wall (s) | Peak RSS | Energy | Gate | Seal |",
                "|---|---|---|---:|---|---:|---:|---:|---|---|",
            ]
        )
        for r in rows:
            rss = f"{r['peak_rss_gb']:.2f} GB" if r["peak_rss_gb"] is not None else "—"
            energy_str = (
                f"{r['energy_wh']:.3f} Wh ({r['avg_watts']:.0f} W, {r['energy_source_class']})"
                if r.get("energy_wh") is not None and r.get("avg_watts") is not None
                else "—"
            )
            gate = (
                "smoke test, unranked"
                if r["tier"] in SMOKE_TIERS
                else f"{r['artifacts_pass']}/{r['artifacts_total']} PASS"
            )
            seal = f"`{str(r['report_sha256'])[:10]}`"
            machine = r["gpu"] or r["cpu"]
            lines.append(
                f"| `{r['tier']}` | {machine} | `{r['gpu_backend']}` | {r['memory_gib']} GiB | "
                f"`{r['profile_id']}` | {r['wall_s']:.2f} | {rss} | {energy_str} | {gate} | {seal} |"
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
    board_json = (
        json.dumps(
            {
                "schema": "nomics-board/2",
                "pipelines": {
                    pipeline: {"benchmarks": rows} for pipeline, rows in by_pipeline(evidence_rows).items()
                },
                "probes": doctor_rows,
            },
            indent=2,
        )
        + "\n"
    )
    board_md = render_markdown(evidence_rows, doctor_rows)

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
