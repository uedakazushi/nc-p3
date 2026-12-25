"""The two cubic rulings determine the normalization of degree sixteen."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_linkage import (
    F, G, N, POINCARE, intersection, polarization, possible_degrees, residual_degrees,
)


class Linkage(unittest.TestCase):
    def test_poincare(self):
        self.assertEqual([intersection(POINCARE, v) for v in [F, G, POINCARE]], [0, 0, -2])

    def test_two_elliptic_cubics(self):
        self.assertEqual([intersection(N, v) for v in [F, G, N]], [3, 3, 16])
        self.assertEqual(polarization(), [1])

    def test_residual(self):
        for elliptic in [F, G]:
            rest = N-elliptic
            self.assertEqual(intersection(rest, rest), 10)
            self.assertEqual(intersection(N, rest), 13)
        self.assertEqual(residual_degrees(), [[13], [6, 7]])

    def test_finite_image(self):
        self.assertEqual(possible_degrees(), ([1, 3], [1]))

    def test_hodge_bound(self):
        bound = intersection(N, F+G)**2//(2*intersection(N, N))
        self.assertEqual(bound, 1)

    def test_relation_degree(self):
        # Kernel, normalized universal bundle along the other axis,
        # then the determinant of its rank-three direct image.
        kernel_degree = 4*(-1)-(-1)
        self.assertEqual(-kernel_degree, 3)
        self.assertEqual(-1-3*kernel_degree, 8)


if __name__ == '__main__':
    unittest.main()
