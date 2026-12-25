from pathlib import Path
import sys
import unittest
from sympy import Matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_low import constant_roots, mul, origins, subgroups


class LowRank(unittest.TestCase):
    def test_rotation_order(self):
        # Trace -2,-1,0,1,2 for a determinant-one integral finite rotation.
        orders = [2, 3, 4, 6, 1]
        possibilities = {m*d for m in orders for d in (1, 2)}
        self.assertEqual({n for n in possibilities if n % 8 == 0}, {8})

    def test_origins(self):
        two, four = subgroups()
        self.assertEqual(len(four), 6)
        for g in [two]+four:
            a = origins(g)
            self.assertEqual(len(a), 16)
            self.assertEqual({mul(4, p) for p in a}, {mul(2, q) for q in g})
        for v in two-{(0, 0)}:
            group = {v, (0, 0)}
            a = origins(group)
            self.assertEqual(len(a), 8)
            self.assertEqual({mul(4, p) for p in a}, {(0, 0)})

    def test_ranks(self):
        for i, count in [(1, 60), (2, 26)]:
            roots = constant_roots(i)
            self.assertEqual(len(roots), count)
            self.assertEqual(Matrix(roots).rank(), 7-i)


if __name__ == "__main__":
    unittest.main()
