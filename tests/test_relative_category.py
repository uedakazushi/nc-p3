"""Exact truncated Hom and Ext over infinitesimal bases."""
import unittest

from computations.relative_category import check, differential


class RelativeCategory(unittest.TestCase):
    def test_closed_fiber(self):
        self.assertEqual([check(i, 1) for i in (-1, 0, 1)], [(4, 0), (1, 0), (0, 0)])

    def test_lifts(self):
        for m in (2, 3):
            self.assertEqual([check(i, m) for i in (-1, 0, 1)],
                             [(4 * m, 0), (m, 0), (0, 0)])

    def test_nonconstant_product(self):
        # Right multiplication of x_2 by x_0 in degree 2, coefficient
        # (1+t)^(-2) = 1 - 2t + 3t^2 modulo t^3.
        p = differential(-1, 0, 3)
        self.assertEqual([p[6 + h, 6] for h in range(3)], [1, -2, 3])
