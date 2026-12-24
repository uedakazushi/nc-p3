import sys
import unittest
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from product_pencils import (  # noqa: E402
    maxima, monomials, quotient_dual, splits, square_bound, weyl_test,
)


class TestProductPencils(unittest.TestCase):
    def test_degrees(self):
        for n in range(1, 6):
            rows = list(splits(20, n))
            self.assertEqual(len(set(rows)), comb(19, n-1))
            self.assertTrue(all(min(row) > 0 and sum(row) == 20 for row in rows))
        self.assertEqual(len(list(monomials(5, 5))), 126)

    def test_square(self):
        self.assertEqual([square_bound(n) for n in (5, 6, 9, 10, 11, 12, 20)],
                         [-2, 0, 0, 4, 4, 6, 20])
        with self.assertRaises(ValueError):
            square_bound(0)

    def test_slopes(self):
        for r, limit in ((3, 9), (4, 10)):
            scores = maxima(r, limit)
            self.assertEqual(len(scores), 4)
            self.assertEqual({k: v for k, v in scores.items() if v[0] >= r+10},
                             {(1, r-1): (r+10, [(10, 10)])})
        self.assertEqual(maxima(4, 10)[1, 1, 2], (13, [(10, 4, 6)]))

    def test_weyl(self):
        self.assertEqual(weyl_test(), ([19, 20, 20], 20, 0, 10))

    def test_cubics(self):
        for d, p in ((3, 33), (2, 1009)):
            with self.assertRaises(ValueError):
                quotient_dual([], d, p)


if __name__ == "__main__":
    unittest.main()
