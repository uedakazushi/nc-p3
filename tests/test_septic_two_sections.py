from itertools import combinations
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_sections import bounds, project


class TwoSections(unittest.TestCase):
    def test_heights(self):
        for r in range(4):
            for bad in combinations((1, 2, 3), r):
                for d in (1, 2, 3):
                    self.assertEqual(project(bad, d), 4-2*(r-int(d in bad)))
                    self.assertEqual(project(bad, d, 2), 4)

    def test_generic(self):
        for bad, bound in (((), 9), ((1,), 5)):
            self.assertEqual(sum(u for h, u in bounds(bad)), bound)

    def test_torsion(self):
        for bad, count in (((1, 2), 1), ((1, 2, 3), 3)):
            self.assertEqual(sum(u is None for h, u in bounds(bad)), count)


if __name__ == "__main__":
    unittest.main()
