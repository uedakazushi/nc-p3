from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_markings import ALL, SIX, cliques, counts, double_from_center, pencils


class PlaneNodeMarkings(unittest.TestCase):
    def test_counts(self):
        self.assertEqual(counts(), (80, 96))

    def test_distinct(self):
        for mask in ALL:
            if mask.bit_count() != 3:
                continue
            for v in ALL:
                if v & mask != v:
                    continue
                group, = cliques(mask, v, 4)
                self.assertEqual({a ^ (63 ^ mask) for a in pencils(mask, v)}, set(group))
                for a in pencils(mask, v):
                    self.assertEqual(sorted((a ^ b).bit_count() for b in group), [1, 1, 1, 3])

    def test_double(self):
        for i in SIX:
            for v in (0, 1 << i):
                group = set(cliques(1 << i, v, 5))
                self.assertEqual(len(group), 16)
                self.assertEqual(group, {double_from_center(i, a) for a in pencils(1 << i, v)})


if __name__ == "__main__":
    unittest.main()
