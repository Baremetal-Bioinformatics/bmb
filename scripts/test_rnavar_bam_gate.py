import contextlib
import gzip
import io
from pathlib import Path
import struct
import tempfile
import unittest

from rnavar_bam_gate import gate_header

HEADER = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200\n@RG\tID:rg\tSM:sample\n"
STAR = b"@CO\tuser command line: STAR --runThreadN 1 --outFileNamePrefix /scratch/r1/ --twopassMode Basic\n"


class BamHeaderGateTest(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)

    def bam(self, name, text, reference_length=200):
        path = Path(self.directory.name) / name
        with gzip.open(path, "wb") as out:
            out.write(b"BAM\x01" + struct.pack("<I", len(text)) + text)
            out.write(struct.pack("<II", 1, 5) + b"chr1\x00" + struct.pack("<I", reference_length))
        return str(path)

    def gate(self, mode, golden, actual):
        stderr = io.TextIOWrapper(io.BytesIO())
        with contextlib.redirect_stderr(stderr):
            return gate_header(golden, actual, mode)

    def test_fastq_requires_one_star_comment_difference(self):
        nomics = self.bam("ours.bam", HEADER + b"@PG\tID:nomics\n")
        golden = self.bam("ref.bam", HEADER + b"@PG\tID:GATK\n" + STAR)
        self.assertTrue(self.gate("star-missing", golden, nomics))
        self.assertFalse(self.gate("exact", golden, nomics))
        self.assertFalse(self.gate("star-missing", nomics, nomics))
        for suffix in [STAR, b"@CO\talgorithm detail\n"]:
            extra = self.bam("extra.bam", HEADER + STAR + suffix)
            self.assertFalse(self.gate("star-missing", extra, nomics))
        for source, changed in [
            (b"VN:1.6", b"VN:1.4"), (b"LN:200", b"LN:199"), (b"ID:rg", b"ID:another"),
        ]:
            edited = self.bam("edited.bam", HEADER.replace(source, changed))
            self.assertFalse(self.gate("star-missing", golden, edited))
        wrong_dict = self.bam("dictionary.bam", HEADER, reference_length=199)
        self.assertFalse(self.gate("star-missing", golden, wrong_dict))

    def test_reference_repeat_changes_only_output_prefix(self):
        golden = self.bam("r1.bam", HEADER + STAR)
        repeat = STAR.replace(b"/r1/", b"/r2/")
        self.assertTrue(self.gate("star-repeat", golden, self.bam("r2.bam", HEADER + repeat)))
        self.assertFalse(self.gate("star-repeat", golden, golden))
        bad = self.bam("bad.bam", HEADER + repeat.replace(b"ThreadN 1", b"ThreadN 2"))
        self.assertFalse(self.gate("star-repeat", golden, bad))


if __name__ == "__main__":
    unittest.main()
