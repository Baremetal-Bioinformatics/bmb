#!/usr/bin/env python3
import io
import unittest

from rnavar_oq_fixture import alter_qualities
from rnavar_star_sort_compare import compare


def sam(name, flags, pos=1):
    return f"{name}\t{flags}\tchr20\t{pos}\t60\t2M\t*\t0\t0\tAA\t5I\n".encode()


class ReviewGateTests(unittest.TestCase):
    def test_oq_maker_changes_only_a_subset_and_keeps_qual(self):
        records = [sam(f"read{i}", 0) for i in range(20)]
        records.insert(0, sam("secondary", 256))
        target = io.BytesIO()
        self.assertEqual(alter_qualities(records, target), (21, 20, 2))
        expected = records.copy()
        for i in (1, 20):
            expected[i] = expected[i].rstrip(b"\n") + b"\tOQ:Z:I5\n"
        self.assertEqual(target.getvalue(), b"".join(expected))
        with self.assertRaisesRegex(ValueError, "OQ-free"):
            alter_qualities(expected, io.BytesIO())

    def test_star_comparison_distinguishes_order_and_duplicate_selection(self):
        a, b, c = sam("a", 0), sam("b", 0), sam("c", 0, 2)
        stats = compare([a, b, c], [b, a, c])
        self.assertEqual(stats["positional_differences"], 2)
        self.assertEqual(stats["coordinates_reordered"], 1)
        self.assertEqual(stats["record_multiset_changes"], 0)

        stats = compare([sam("a", 1024), b, c], [sam("b", 1024), a, c])
        self.assertEqual(stats["record_multiset_changes"], 2)
        self.assertEqual(stats["lost_duplicate_flags"], 1)
        self.assertEqual(stats["gained_duplicate_flags"], 1)
        with self.assertRaisesRegex(ValueError, "coordinate groups differ"):
            compare([a], [c])


if __name__ == "__main__":
    unittest.main()
