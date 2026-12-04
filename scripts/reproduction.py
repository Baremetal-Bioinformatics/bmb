"""Classify already validated benchmark rows. No filesystem or GitHub access."""

from collections import defaultdict
from decimal import Decimal
from statistics import median

from check_evidence import is_sha256

SMOKE_TIERS = {"quick-synthetic-v1"}
IDENTITY = ("pipeline", "descriptor_sha256", "reference_identity", "tier")


def group_key(row):
    hardware = row["hardware_class"]
    return tuple(row[key] for key in IDENTITY) + (
        hardware["chip_model"], hardware["memory_tier_gib"], hardware["backend"],
    )


def independent(left, right):
    # Accounts come exclusively from the introducing PR via the curated sidecar.
    if not left["account"] or not right["account"] or left["report_sha256"] == right["report_sha256"]:
        return False
    if left["rerun_of"] == right["file"] or right["rerun_of"] == left["file"]:
        return True
    a, b = left["machine_fingerprint"], right["machine_fingerprint"]
    return (left["account"].casefold() != right["account"].casefold()
            and is_sha256(a) and is_sha256(b) and a != b)


def independent_count(rows):
    # Largest pairwise-independent set. First-fit can undercount when one account
    # uses several machines. A lone gated result is always the baseline (n=1).
    best = 1
    candidates = [row for row in rows if row["account"]]
    pending = [(candidates, 0)]
    while pending:
        candidates, size = pending.pop()
        if size + len(candidates) <= best:
            continue
        if not any(r["rerun_of"] for r in candidates):
            # Repeated accounts or installs cannot add independent results.
            accounts = {r["account"].casefold() for r in candidates}
            machines = {r["machine_fingerprint"] for r in candidates}
            if size + min(len(accounts), len(machines)) <= best:
                continue
        first, *rest = candidates
        best = max(best, size + 1)
        pending.append((rest, size))
        pending.append(([r for r in rest if independent(first, r)], size + 1))
    return best


def measure(rows, field, percent, disagreements):
    # Median includes every reading, averaging the middle two for even n.
    # Compare decimal readings before rounding for inclusive percentage bounds.
    values = [Decimal(str(r[field])) for r in rows]
    center = median(values)
    for row, value in zip(rows, values):
        if abs(value - center) * 100 > center * percent:
            disagreements[row["file"]].append(field)
    return float(center)


def summarize(rows):
    first = rows[0]
    disagreements = defaultdict(list)
    if any(r["artifact_digests"] != first["artifact_digests"] for r in rows):
        # No trusted baseline within the class: flag every participant.
        for row in rows:
            disagreements[row["file"]].append("artifact_digests")

    wall = measure(rows, "wall_s", 15, disagreements)
    by_source = defaultdict(list)
    for row in rows:
        if row["energy_wh"] is not None:
            by_source[row["energy_source_class"]].append(row)
    energy = {}
    for source, readings in sorted(by_source.items()):
        center = measure(readings, "energy_wh", 20, disagreements)
        energy[source] = {"median_wh": center, "n": len(readings)}

    n = independent_count(rows)
    return {
        **{key: first[key] for key in IDENTITY}, "hardware_class": first["hardware_class"],
        "level": "reproduced" if n >= 2 and not disagreements else "gated",
        "n": n, "median_wall_s": wall,
        "wall_s_spread": {"min": min(r["wall_s"] for r in rows), "max": max(r["wall_s"] for r in rows)},
        "energy_by_class": energy, "members": [r["file"] for r in rows],
        "disagreements": dict(disagreements),
    }


def hardware_classes(rows):
    groups = defaultdict(list)
    for row in rows:
        if row["tier"] not in SMOKE_TIERS:
            groups[group_key(row)].append(row)
    return [summarize(sorted(group, key=lambda r: r["file"])) for _, group in sorted(groups.items())]
