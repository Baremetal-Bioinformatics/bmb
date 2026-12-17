#!/usr/bin/env python3
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import zipfile

from rnaseq_val_compare import bam_header_norm, compare_bam_headers, compare, saturation_endpoint


class BamHeaderTests(unittest.TestCase):
    def test_command_line_normalization_preserves_program_chain_and_comments(self):
        source = (b"@HD\tVN:1.6\tSO:coordinate\n"
                  b"@PG\tID:samtools\tPN:samtools\tPP:STAR\tVN:1.24\tCL:samtools cat input.bam\n"
                  b"@PG\tID:samtools.1\tPN:samtools\tPP:samtools\tVN:1.24\tCL:samtools sort -\n"
                  b"@CO\tuser command line: STAR --threads 1\n@CO\tother comment\n")
        normalized = bam_header_norm(source)
        self.assertEqual(normalized, bam_header_norm(source.replace(b"cat input.bam", b"cat other.bam")))
        self.assertNotEqual(normalized, bam_header_norm(source.replace(b"PP:STAR", b"PP:other")))
        self.assertNotEqual(normalized, bam_header_norm(source.replace(b"VN:1.24", b"VN:1.23")))
        self.assertNotEqual(normalized, bam_header_norm(source.replace(b"other comment", b"altered comment")))
        without_sort = b"\n".join(line for line in source.split(b"\n") if b"ID:samtools.1" not in line)
        self.assertNotEqual(normalized, bam_header_norm(without_sort))

    def test_star_comment_cardinality(self):
        base = b"@HD\tVN:1.6\tSO:coordinate\n@CO\tother comment\n"
        star = b"@CO\tuser command line: STAR --threads 1\n"
        self.assertTrue(compare_bam_headers(base + star, base, False))
        self.assertTrue(compare_bam_headers(base + star, base + star, True))
        for g, o in [(base, base), (base + star * 2, base), (base + star, base + star)]:
            with self.assertRaises(ValueError):
                compare_bam_headers(g, o, False)


class SalmonTests(unittest.TestCase):
    def test_masks_only_run_fields_and_compares_decoded_rds(self):
        meta = {"num_mapped": 12, "start_time": "start", "end_time": "end",
                "peak_rss_kb": 9, "total_time_seconds": 1.2}
        log = b"start: one\nend:   two\ncompatible rate: 85.0000%\n"
        with tempfile.TemporaryDirectory() as temp:
            golden, ours = Path(temp) / "golden", Path(temp) / "ours"
            golden.write_text(json.dumps(meta, indent=2))
            ours.write_text(json.dumps(dict(meta, total_time_seconds=2.3, peak_rss_kb=10), indent=2))
            rel = "star_salmon/S/aux_info/meta_info.json"
            self.assertEqual(compare(rel, golden, ours, "samtools")[0], "norm:salmon-meta")
            ours.write_text(json.dumps(dict(meta, total_time_seconds=2.3, num_mapped=13), indent=2))
            self.assertEqual(compare(rel, golden, ours, "samtools")[0], "DIFF")
            rel = "star_salmon/S/logs/salmon_quant.log"
            golden.write_bytes(log)
            ours.write_bytes(log.replace(b"one", b"three"))
            self.assertEqual(compare(rel, golden, ours, "samtools")[0], "norm:salmon-log")
            ours.write_bytes(log.replace(b"85.", b"86."))
            self.assertEqual(compare(rel, golden, ours, "samtools")[0], "DIFF")
            rel = "star_salmon/S/libParams/flenDist.txt"
            golden.write_bytes(b"0e0\t5e-1\t5e-1\n")
            ours.write_bytes(b"0e0\t4.9e-1\t5e-1\n")
            verdict, detail = compare(rel, golden, ours, "samtools")
            self.assertEqual(verdict, "DIFF")
            self.assertIn("length bin 1", detail)
            rel = "star_salmon/salmon.merged.gene.SummarizedExperiment.rds"
            golden.write_bytes(gzip.compress(b"X\n" * 50_000, mtime=1))
            ours.write_bytes(gzip.compress(b"X\n" * 50_000, mtime=2))
            self.assertEqual(compare(rel, golden, ours, "samtools")[0], "gz-bytes")
            ours.write_bytes(gzip.compress(b"X\n" * 50_000 + b"0", mtime=2))
            self.assertEqual(compare(rel, golden, ours, "samtools"), ("DIFF", "decoded XDR differs at byte 100000"))


class ResidualGateTests(unittest.TestCase):
    def test_cli_fails_on_injected_diff_even_in_an_unstable_fastqc_report(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            golden = root / "golden"
            ours = root / "ours"
            fit = Path("star_salmon/dupradar/intercepts_slope/S_intercept_slope.txt")
            report = Path("fastqc/trim/S_fastqc.zip")
            for directory in (golden, ours):
                (directory / fit.parent).mkdir(parents=True)
                (directory / report.parent).mkdir(parents=True)
            (golden / fit).write_bytes(b"1.1\n2.0\n")
            (ours / fit).write_bytes(b"1.2\n2.0\n")
            with zipfile.ZipFile(golden / report, "w") as archive:
                archive.writestr("S_fastqc/fastqc_data.txt", b"same\n1\t3.1\n")
                archive.writestr("S_fastqc/summary.txt", b"PASS\n")
            extracted = ours / report.with_suffix("")
            extracted.mkdir()
            (extracted / "fastqc_data.txt").write_bytes(b"same\n1\t3.2\n")
            (extracted / "summary.txt").write_bytes(b"PASS\n")
            stable = root / "stable.txt"
            stable.write_text(f"SAME ./{fit}\nDIFF ./{report}\n")
            pins = root / "pins.tsv"
            fit_line = b"1.2\n".hex()
            report_line = b"1\t3.2\n".hex()
            pins.write_text(f"{fit}\t1\t{fit_line}\n{report}!fastqc_data.txt\t2\t{report_line}\n")
            command = [sys.executable, str(Path(__file__).with_name("rnaseq_val_compare.py")),
                       str(golden), str(ours), "--r1r2", str(stable), "--accepted-residuals", str(pins)]
            accepted = subprocess.run(command, capture_output=True, check=False)
            self.assertEqual(accepted.returncode, 0, accepted.stdout)
            self.assertEqual(accepted.stdout.count(b"ACCEPTED RESIDUAL"), 2)
            for path, expected, regressions in [
                (ours / fit, b"1.2\n2.0\n", (b"1.3\n2.0\n", b"1.1\n2.0\n", b"1.2\n2.1\n")),
                (extracted / "fastqc_data.txt", b"same\n1\t3.2\n", (b"new\n1\t3.2\n", b"same\n1\t3.3\n")),
                (extracted / "summary.txt", b"PASS\n", (b"FAIL\n",)),
            ]:
                for regression in regressions:
                    path.write_bytes(regression)
                    self.assertEqual(subprocess.run(command, capture_output=True).returncode, 1)
                path.write_bytes(expected)

    def test_saturation_keeps_structure_and_endpoint(self):
        depths = ",".join(map(str, range(5, 101, 5)))
        plot = (f"x=c({depths})\n" + "".join(
            f"{key}=c(" + "1," * 19 + "2)\n" for key in "yzw") + "plot()\n").encode()
        expected = saturation_endpoint(plot)
        self.assertEqual(expected, saturation_endpoint(plot.replace(b"1,1,2)", b"1,0,2)")))
        self.assertNotEqual(expected, saturation_endpoint(plot.replace(b"1,2)", b"1,3)")))
        self.assertNotEqual(expected, saturation_endpoint(plot.replace(b"plot()", b"plot(1)")))
        with self.assertRaises(ValueError):
            saturation_endpoint(plot.replace(b"1,1,2)", b"1,2)"))


if __name__ == "__main__":
    unittest.main()
