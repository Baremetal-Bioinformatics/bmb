#!/usr/bin/env python3
"""Compare a bmb output tree with a golden nf-core results tree, file by file.

    python3 -I scripts/rnaseq_val_compare.py GOLDEN_RESULTS OURS [--r1r2 DIFF_TXT]
        [--map OURS_REL=GOLDEN_REL ...] [--samtools PATH] > table.tsv
        [--accepted-residuals TSV --bmb PATH]
    python3 -I scripts/rnaseq_val_compare.py FASTQC_V110_REPORTS BMB_TRIM_REPORTS
        --fastqc-dup-v1.1.0 > duplication.tsv

The denominator is the golden tree: every file under GOLDEN_RESULTS gets one row, and every
file of ours with no golden counterpart gets an EXTRA row. Nothing the PR under test added is
used to decide a verdict: files are compared with plain bytes, gzip decoding (Python's zlib),
`samtools view` record streams, or one of the normalizations written in docs/GATES.md
(named in the row). Verdicts:

    bytes        identical files
    gz-bytes     identical after gzip decoding only
    zip-members  FastQC zip: fastqc_data.txt and summary.txt identical to ours
    records      BAM: `samtools view` streams identical (counts > 0) and headers identical
                 except @PG command-line fields and STAR's command-line @CO
    norm:<rule>  identical after a GATES normalization (log-final, picard-metrics)
    DIFF         differs (first differing line in the detail column)
    MISSING      golden file bmb does not write
    EXTRA        bmb file with no golden counterpart

--r1r2 takes the reference's own r1-vs-r2 listing (lines "SAME ./path" / "DIFF ./path") and
adds that column, so a reader can see which golden files are stable between reference runs.
--fastqc-dup-v1.1.0 is a separate gate for the two trimmed FastQC reports. It compares
only the Sequence Duplication Levels module and its summary status line, byte for byte.
"""
import argparse
import filecmp
import gzip
import hashlib
import json
from itertools import zip_longest
import os
import re
import subprocess
import sys
import tempfile
import zipfile

LOG_FINAL_VOLATILE = re.compile(
    r"^(\s*(Started job on|Started mapping on|Finished on|Mapping speed, Million of reads per hour) \|\t).*$"
)
FASTQC_MEMBERS = ("fastqc_data.txt", "summary.txt")
DUPLICATION_MODULE = b"Sequence Duplication Levels"
DUPLICATION_HEADER = re.compile(rb"^>>" + DUPLICATION_MODULE + rb"\t[^\n]*\n", re.MULTILINE)
FASTQC_MARKER = re.compile(rb"^>>[^\n]*(?:\n|\Z)", re.MULTILINE)

# Required per-sample Salmon outputs take precedence over optional-module directory
# exemptions so a sample named e.g. `stringtie`, `deseq2_qc`, `qualimap`, or `preseq`
# cannot silently lose required quantification outputs.
REQUIRED_SALMON_PATTERNS = (
    re.compile(r"^star_salmon/[^/]+/(?:quant\.sf|quant\.genes\.sf|lib_format_counts\.json)$"),
    re.compile(
        r"^star_salmon/[^/]+/aux_info/(?:ambig_info\.tsv|fld\.gz|expected_bias\.gz|observed_bias\.gz|observed_bias_3p\.gz)$"
    ),
)

# Golden nf-core/rnaseq files that bmb rnaseq intentionally does not produce.
# Under --accepted-residuals, missing golden files fail unless matched here.
INTENTIONALLY_OMITTED_PATTERNS = (
    # MultiQC report, data tables, and plots
    re.compile(r"^multiqc/"),
    # Nextflow execution trace, report, timeline, DAG, params, and versions
    re.compile(r"^pipeline_info/"),
    # Rendered FastQC HTML pages (text members of *_fastqc.zip are gated)
    re.compile(r"^fastqc/(?:raw|trim)/[^/]+_fastqc\.html$"),
    # Trimmed FASTQs stay in memory during fused `bmb rnaseq`
    re.compile(r"^trimgalore/[^/]+\.(?:fq|fastq)\.gz$"),
    # Optional/unported nf-core modules (StringTie, DESeq2 QC, Qualimap, Preseq)
    re.compile(r"^star_salmon/(?:stringtie|deseq2_qc|qualimap|preseq)/"),
    re.compile(r"^qualimap/"),
    # STAR verbose/progress logs (Log.final.out and SJ.out.tab are gated)
    re.compile(r"^star_salmon/log/[^/]+\.(?:Log\.out|Log\.progress\.out)$"),
    # Optional Salmon outputs bmb-quant does not write. Its reports, logs and the two
    # SummarizedExperiment objects are written, so they are required (NEW_SALMON_OUTPUTS)
    re.compile(r"^star_salmon/[^/]+/aux_info/eq_classes\.txt(?:\.gz)?$"),
    re.compile(r"^star_salmon/[^/]+/aux_info/bootstrap/"),
    # Rendered PDF plots from RSeQC and dupRadar (gene_data and intercepts_slope are gated)
    re.compile(r"^star_salmon/(?:rseqc|dupradar)/.*\.pdf$"),
)


def is_intentionally_omitted(rel):
    if any(pattern.search(rel) for pattern in REQUIRED_SALMON_PATTERNS):
        return False
    return any(pattern.search(rel) for pattern in INTENTIONALLY_OMITTED_PATTERNS)


def read(path):
    with open(path, "rb") as f:
        return f.read()


def gunzip(data):
    return gzip.decompress(data)


def first_diff(a, b):
    la, lb = a.split(b"\n"), b.split(b"\n")
    for i, (x, y) in enumerate(zip(la, lb)):
        if x != y:
            return f"line {i + 1}: golden={x[:120]!r} ours={y[:120]!r}"
    return f"line counts golden={len(la)} ours={len(lb)}"


def norm_log_final(data):
    out = []
    for line in data.decode("utf-8", "replace").split("\n"):
        m = LOG_FINAL_VOLATILE.match(line)
        out.append(m.group(1) + "<volatile>" if m else line)
    return "\n".join(out).encode()


def norm_picard_metrics(data):
    lines = data.split(b"\n")
    return b"\n".join(l for i, l in enumerate(lines) if i not in (1, 3))


def bam_stream(samtools, path, header):
    args = [samtools, "view", "--no-PG", "-@", "8"] + (["-H"] if header else []) + [path]
    proc = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    h = hashlib.sha256()
    n = 0
    lines = []
    while True:
        chunk = proc.stdout.read(1 << 22)
        if not chunk:
            break
        h.update(chunk)
        n += chunk.count(b"\n")
        if header:
            lines.append(chunk)
    err = proc.stderr.read()
    if proc.wait() != 0:
        raise RuntimeError(f"samtools view failed on {path}: {err[:200]!r}")
    return h.hexdigest(), n, b"".join(lines)


def bam_header_norm(text):
    keep = []
    for line in text.split(b"\n"):
        if line.startswith(b"@CO\tuser command line: STAR "):
            continue
        if line.startswith(b"@PG\t"):
            line = b"\t".join(field for field in line.split(b"\t") if not field.startswith(b"CL:"))
        keep.append(line)
    return b"\n".join(keep)


def compare_bam_headers(golden, ours, reference_repeat):
    prefix = b"@CO\tuser command line: STAR "
    counts = tuple(sum(line.startswith(prefix) for line in text.split(b"\n")) for text in (golden, ours))
    expected = (1, int(reference_repeat))
    if counts != expected:
        raise ValueError(f"STAR @CO counts golden/ours {counts}, expected {expected}")
    return bam_header_norm(golden) == bam_header_norm(ours)


def load_residuals(path):
    residuals = {}
    with open(path, encoding="ascii") as file:
        for lineno, row in enumerate(file, 1):
            row = row.rstrip("\n")
            if not row or row.startswith("#"):
                continue
            try:
                rel, line, encoded = row.split("\t")
                line = int(line)
                valid_path = re.fullmatch(
                    r"star_salmon/dupradar/intercepts_slope/[^/]+_intercept_slope\.txt"
                    r"|fastqc/trim/[^/]+_fastqc\.zip!fastqc_data\.txt", rel)
                if (not valid_path or line < 1 or line in residuals.get(rel, {})
                        or not re.fullmatch(r"(?:[0-9a-f]{2})+", encoded)):
                    raise ValueError("invalid or duplicate path, line number, or hex bytes")
                residuals.setdefault(rel, {})[line] = bytes.fromhex(encoded)
            except ValueError as error:
                raise ValueError(f"{path}:{lineno}: {error}") from error
    return residuals


def compare_lines(golden, ours, pins):
    g = golden.splitlines(keepends=True)
    o = ours.splitlines(keepends=True)
    accepted = []
    for number, (left, right) in enumerate(zip_longest(g, o), 1):
        if number in pins:
            if left is None or right != pins[number]:
                return "DIFF", f"line {number} does not match the pinned bmb bytes"
            if left != right:
                accepted.append(number)
        elif left != right:
            return "DIFF", f"unlisted line {number}: golden={left!r} ours={right!r}"
    if pins and max(pins) > min(len(g), len(o)):
        return "DIFF", "listed line absent from one or both files"
    if accepted:
        return "residual", "ACCEPTED RESIDUAL lines " + ",".join(map(str, accepted))
    return "bytes", f"{len(ours)} B"


def bai_two_sided(bmb, golden, ours):
    with tempfile.TemporaryDirectory() as scratch:
        rebuilt = os.path.join(scratch, "rebuilt.bai")
        for side in (golden, ours):
            subprocess.run([bmb, "dev", "samtools-bai", side.removesuffix(".bai"), rebuilt],
                           stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, check=True)
            if not filecmp.cmp(side, rebuilt, shallow=False):
                return False
            os.unlink(rebuilt)
    return True


def saturation_endpoint(plot):
    """Retain the full plot structure and exact 100% endpoints."""
    lines = plot.split(b"\n")
    for name in (b"y", b"z", b"w"):
        vector = re.compile(name + rb"=c\((?:[0-9]+,){19}([0-9]+)\)")
        matches = [(i, match) for i, line in enumerate(lines) if (match := vector.fullmatch(line))]
        if len(matches) != 1:
            raise ValueError(f"expected one 20-point RSeQC vector for {name.decode()}")
        i, match = matches[0]
        lines[i] = name + b"=" + match[1]
    if lines.count(b"x=c(" + b",".join(str(i).encode() for i in range(5, 101, 5)) + b")") != 1:
        raise ValueError("unexpected RSeQC saturation depths")
    return lines


SALMON_TIMING = ("start_time", "end_time", "total_time_seconds", "peak_rss_kb")
SALMON_META_LINE = re.compile(
    rb'^(  "(?:' + b"|".join(k.encode() for k in SALMON_TIMING) + rb')": )[^\n]+(?=,$|$)',
    re.MULTILINE,
)
SALMON_LOG_LINE = re.compile(rb"^(start: |end:   ).+$", re.MULTILINE)
NEW_SALMON_OUTPUTS = (
    "/cmd_info.json", "/aux_info/meta_info.json", "/libParams/flenDist.txt",
    "/logs/salmon_quant.log", ".SummarizedExperiment.rds",
)


def norm_salmon_meta(data):
    meta = json.loads(data)
    for key, types in zip(SALMON_TIMING, (str, str, (int, float), int)):
        if not isinstance(meta.get(key), types) or isinstance(meta.get(key), bool):
            raise ValueError(f"missing or invalid Salmon metadata field {key}")
    # Mask exactly the four top-level values, preserving all deterministic bytes.
    def mask(match):
        comma = b"," if match[0].endswith(b",") else b""
        return match[1] + b"<run>" + comma
    result, count = SALMON_META_LINE.subn(mask, data)
    if count != len(SALMON_TIMING):
        raise ValueError("expected four top-level Salmon timing and memory fields")
    return result


def compare_rds(g, o):
    if filecmp.cmp(g, o, shallow=False):
        return "bytes", f"{os.path.getsize(g)} B"
    offset = 0
    with gzip.open(g, "rb") as golden, gzip.open(o, "rb") as ours:
        while True:
            a, b = golden.read(64 * 1024), ours.read(64 * 1024)
            if a != b:
                i = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
                return "DIFF", f"decoded XDR differs at byte {offset + i}"
            if not a:
                return "gz-bytes", f"{offset} B decoded"
            offset += len(a)


def compare(rel, g, o, samtools, reference_repeat=False, bmb=None, pins=None, gate=False):
    if rel.endswith(".bam"):
        _, _, ghead = bam_stream(samtools, g, True)
        _, _, ohead = bam_stream(samtools, o, True)
        hdr_same = compare_bam_headers(ghead, ohead, reference_repeat)
        if filecmp.cmp(g, o, shallow=False):
            return "bytes", f"{os.path.getsize(g)} B"
        gh, gn, _ = bam_stream(samtools, g, False)
        oh, on, _ = bam_stream(samtools, o, False)
        if gn == 0 or on == 0:
            return "DIFF", f"empty decode golden={gn} ours={on}"
        if gh == oh and hdr_same:
            return "records", f"{gn} records; header equal after command-line normalization"
        detail = f"records golden={gn} ours={on} stream {'equal' if gh == oh else 'differs'}; header {'equal' if hdr_same else 'differs'}"
        return "DIFF", detail
    if rel.endswith(".SummarizedExperiment.rds"):
        return compare_rds(g, o)
    gd, od = read(g), read(o)
    if pins:
        return compare_lines(gd, od, pins)
    if gd == od:
        return "bytes", f"{len(gd)} B"
    if rel.endswith("/aux_info/meta_info.json"):
        gnorm, onorm = norm_salmon_meta(gd), norm_salmon_meta(od)
        if gnorm == onorm:
            return "norm:salmon-meta", ", ".join(SALMON_TIMING)
        return "DIFF", first_diff(gnorm, onorm)
    if rel.endswith("/logs/salmon_quant.log"):
        gnorm, gc = SALMON_LOG_LINE.subn(rb"\1<run>", gd)
        onorm, oc = SALMON_LOG_LINE.subn(rb"\1<run>", od)
        if gc == oc == 2 and gnorm == onorm:
            return "norm:salmon-log", "start and end timestamps"
        return "DIFF", first_diff(gnorm, onorm)
    if rel.endswith("/libParams/flenDist.txt"):
        for i, (a, b) in enumerate(zip_longest(gd.split(b"\t"), od.split(b"\t"))):
            if a != b:
                return "DIFF", f"length bin {i}: golden={a!r} ours={b!r}"
    if bmb and rel.endswith(".bam.bai") and bai_two_sided(bmb, g, o):
        return "bai-two-sided", "our indexer reproduced each published index from its own BAM"
    if gate and rel.endswith(".junctionSaturation_plot.r"):
        if saturation_endpoint(gd) != saturation_endpoint(od):
            raise ValueError("unseeded RSeQC plot structure or 100% endpoint differs")
        return "norm:rseqc-endpoint", "exact plot structure and 100% endpoints; unseeded partial depths differ"
    if rel.endswith(".gz") and gd[:2] == b"\x1f\x8b" and od[:2] == b"\x1f\x8b":
        gu, ou = gunzip(gd), gunzip(od)
        if gu == ou:
            return "gz-bytes", f"{len(gu)} B decoded"
        return "DIFF", "decoded: " + first_diff(gu, ou)
    if rel.endswith("Log.final.out"):
        if norm_log_final(gd) == norm_log_final(od):
            return "norm:log-final", "timestamps + mapping speed"
        return "DIFF", first_diff(norm_log_final(gd), norm_log_final(od))
    if rel.endswith(".metrics.txt") and b"htsjdk.samtools.metrics" in gd[:200]:
        if norm_picard_metrics(gd) == norm_picard_metrics(od):
            return "norm:picard-metrics", "lines 2 and 4 (command line, start time)"
        return "DIFF", first_diff(norm_picard_metrics(gd), norm_picard_metrics(od))
    return "DIFF", first_diff(gd, od)


def fastqc_members(path, wanted=FASTQC_MEMBERS):
    if path.endswith(".zip"):
        with zipfile.ZipFile(path) as archive:
            return {
                os.path.basename(name): archive.read(name)
                for name in archive.namelist()
                if os.path.basename(name) in wanted
            }
    return {base: read(os.path.join(path, base)) for base in wanted
            if os.path.isfile(os.path.join(path, base))}


def fastqc_zip(rel, g, ours_root, pins=None):
    """Golden FastQC zip vs our zip or our extracted <name>_fastqc/ directory."""
    members = fastqc_members(g)
    ozip = os.path.join(ours_root, rel)
    ours = fastqc_members(ozip if os.path.exists(ozip) else ozip.removesuffix(".zip"), members)
    if not ours:
        return None
    if set(members) != set(FASTQC_MEMBERS) or ours.keys() != members.keys():
        raise ValueError("expected fastqc_data.txt and summary.txt")
    if members["summary.txt"] != ours["summary.txt"]:
        return "DIFF", "summary.txt: " + first_diff(members["summary.txt"], ours["summary.txt"])
    if pins:
        verdict, detail = compare_lines(members["fastqc_data.txt"], ours["fastqc_data.txt"], pins)
        if verdict != "bytes":
            return verdict, f"fastqc_data.txt: {detail}"
    elif members["fastqc_data.txt"] != ours["fastqc_data.txt"]:
        return "DIFF", "fastqc_data.txt: " + first_diff(members["fastqc_data.txt"], ours["fastqc_data.txt"])
    return "zip-members", "fastqc_data.txt + summary.txt"


def fastqc_report_paths(root):
    reports = {}
    for name in sorted(os.listdir(root)):
        path = os.path.join(root, name)
        if name.endswith("_fastqc") and os.path.isdir(path):
            reports[name] = path
        elif name.endswith("_fastqc.zip") and os.path.isfile(path):
            reports.setdefault(name.removesuffix(".zip"), path)
    return reports


def fastqc_duplication(path):
    members = fastqc_members(path)
    data, summary = (members[name] for name in FASTQC_MEMBERS)
    headers = list(DUPLICATION_HEADER.finditer(data))
    if len(headers) != 1:
        raise ValueError(f"{path}: expected one Sequence Duplication Levels module, found {len(headers)}")
    end = FASTQC_MARKER.search(data, headers[0].end())
    if end is None or end.group().rstrip(b"\r\n") != b">>END_MODULE":
        raise ValueError(f"{path}: missing duplication module terminator")
    status = [line for line in summary.splitlines(keepends=True)
              if line.split(b"\t")[1:2] == [DUPLICATION_MODULE]]
    if len(status) != 1:
        raise ValueError(f"{path}: expected one duplication summary line, found {len(status)}")
    return data[headers[0].start():end.end()], status[0]


def fastqc_duplication_gate(golden, ours):
    check = "fastqc-dup-v1.1.0"
    print("verdict\tcheck\treport\tmember\tdetail")
    try:
        gold_paths, our_paths = fastqc_report_paths(golden), fastqc_report_paths(ours)
        if len(gold_paths) != 2 or gold_paths.keys() != our_paths.keys():
            raise ValueError(f"expected two matching report names: golden={sorted(gold_paths)} ours={sorted(our_paths)}")
    except (OSError, ValueError) as error:
        print(f"DIFF\t{check}\t-\t-\t{error}")
        return 1

    failed = False
    for report, path in gold_paths.items():
        try:
            expected, actual = fastqc_duplication(path), fastqc_duplication(our_paths[report])
        except (OSError, ValueError, KeyError, zipfile.BadZipFile) as error:
            print(f"DIFF\t{check}\t{report}\t-\t{error}")
            failed = True
            continue
        for member, left, right in zip(FASTQC_MEMBERS, expected, actual):
            if left == right:
                print(f"bytes\t{check}\t{report}\t{member}\t{len(left)} B")
            else:
                print(f"DIFF\t{check}\t{report}\t{member}\t{first_diff(left, right)}")
                failed = True
    return int(failed)


def walk(root):
    out = set()
    for dp, _, files in os.walk(root):
        for f in files:
            out.add(os.path.relpath(os.path.join(dp, f), root))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("golden")
    ap.add_argument("ours")
    ap.add_argument("--r1r2")
    ap.add_argument("--map", action="append", default=[], help="OURS_REL=GOLDEN_REL")
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--reference-repeat", action="store_true", help="both BAMs are STAR reference outputs")
    ap.add_argument("--accepted-residuals", metavar="TSV",
                    help="gate comparable stable files, using exact bmb pins for listed lines")
    ap.add_argument("--bmb", help="enable two-sided BAI reproduction using this executable")
    ap.add_argument("--fastqc-dup-v1.1.0", dest="fastqc_dup", action="store_true",
                    help="compare only duplication module and summary bytes for two trimmed FastQC reports")
    a = ap.parse_args()
    if a.fastqc_dup:
        return fastqc_duplication_gate(a.golden, a.ours)
    if not os.path.isdir(a.golden) or not os.path.isdir(a.ours):
        ap.error("golden and ours must be existing results directories")
    residuals = load_residuals(a.accepted_residuals) if a.accepted_residuals else {}
    stab = {}
    if a.r1r2:
        for line in open(a.r1r2):
            parts = line.split(None, 1)
            if len(parts) == 2:
                stab[parts[1].strip().removeprefix("./")] = parts[0]
    gold = walk(a.golden)
    ours = walk(a.ours)
    mapping = dict(m.split("=", 1) for m in a.map)
    rev = {v: k for k, v in mapping.items()}
    used = set()
    print("verdict\tr1_vs_r2\tgolden_path\tdetail")
    counts = {}
    failed = False
    gated = 0
    for rel in sorted(gold):
        orel = rev.get(rel, rel)
        g = os.path.join(a.golden, rel)
        o = os.path.join(a.ours, orel)
        st = stab.get(rel, "NA")
        fastqc = rel.endswith("_fastqc.zip")
        pins = residuals.pop(f"{rel}!fastqc_data.txt" if fastqc else rel, None)
        try:
            if fastqc and (r := fastqc_zip(rel, g, a.ours, pins)) is not None:
                v, d = r
                used.add(orel)
                used.update(x for x in ours if x.startswith(os.path.join(os.path.dirname(rel), os.path.basename(rel)[:-4])))
            elif orel in ours:
                used.add(orel)
                v, d = compare(rel, g, o, a.samtools, a.reference_repeat, a.bmb, pins,
                               gate=bool(a.accepted_residuals))
            else:
                v, d = "MISSING", ""
        except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError, zipfile.BadZipFile, EOFError) as e:
            v, d = "DIFF", f"error: {e}"
            failed = True
        if a.accepted_residuals:
            # Repeated-reference instability is report-only. All trimmed FastQC bytes,
            # listed pins, and the RSeQC endpoint remain gated regardless of repeats.
            # Missing required outputs fail the gate; only explicitly allowlisted
            # nf-core artifacts may be absent.
            stable = st == "SAME" if a.r1r2 else True
            new_salmon = rel.startswith("star_salmon/") and rel.endswith(NEW_SALMON_OUTPUTS)
            must_match = stable or bool(pins) or rel.startswith("fastqc/trim/") or new_salmon
            allowed_missing = is_intentionally_omitted(rel) and not pins
            gated += int(must_match and v != "MISSING")
            failed |= must_match and v == "DIFF"
            if v == "MISSING":
                if allowed_missing:
                    d = "intentionally omitted"
                else:
                    d = "required output missing"
                    failed = True
        counts[v] = counts.get(v, 0) + 1
        print(f"{v}\t{st}\t{rel}\t{d}")
    for orel in sorted(ours - used):
        counts["EXTRA"] = counts.get("EXTRA", 0) + 1
        print(f"EXTRA\tNA\t{orel}\t")
    summary = " ".join(f"{k}={v}" for k, v in sorted(counts.items()))
    print(f"# golden files: {len(gold)}; ours: {len(ours)}; {summary}", file=sys.stderr)
    print(f"# {summary}")
    if residuals:
        print(f"unmatched residual paths: {sorted(residuals)}", file=sys.stderr)
    if a.accepted_residuals:
        return int(failed or bool(residuals) or gated == 0)


if __name__ == "__main__":
    raise SystemExit(main())
