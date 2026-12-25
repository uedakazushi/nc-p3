from collections import Counter
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_pair_period import constants, dot, octad_roots, verify_period


class PairPeriod(unittest.TestCase):
    def test_type(self):
        roots = constants()
        degree = Counter(sum(abs(dot(s, r)) == 4 for r in roots) for s in roots)
        self.assertEqual(degree, {0: 2, 16: 24})
        self.assertEqual(Counter(roots.values()), {(1, 0): 8, (0, 1): 10,
                                                  (1, 1): 8})

    def test_moving(self):
        moving = [r for r, _, _ in octad_roots()
                  if all(dot(s, r) == 0 for s in constants())]
        self.assertEqual(len(moving), 4)
        self.assertTrue(all(r[:4] == r[4:] or
                            r[:4] == tuple(-x for x in r[4:])
                            for r in moving))

    def test_reflection(self):
        self.assertEqual(verify_period(), 26*126)


if __name__ == "__main__":
    unittest.main()
