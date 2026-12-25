"""Dimension checks for involutions, including the excluded plane case."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_partners import count_rows, fixed_plane, monomials, tangent


class InvolutionTests(unittest.TestCase):
    def test_symmetry(self):
        for p in (1, 2, 3):
            for d in (4, 8):
                self.assertEqual(sum(monomials(p, d)), sum(monomials(4-p, d)))

    def test_trace(self):
        self.assertEqual([[sum(monomials(p, d)) for d in (4, 8)] for p in (3, 2)],
                         [[9, 25], [3, 5]])

    def test_dimension(self):
        self.assertEqual(tangent(4, 1, 6), 44)
        self.assertEqual([r[3] for r in count_rows()], [27, 28, 25, 22, 19, 24])

    def test_character_formula(self):
        for p, e, k, u, *_ in count_rows():
            self.assertEqual(2*u, 43 + (2*k-6)*sum(monomials(p, 4))
                             - e*sum(monomials(p, 8)))

    def test_bound(self):
        self.assertEqual([44-r[-1] for r in count_rows()], [6, 8, 6, 6, 8, 6])

    def test_excluded_plane(self):
        self.assertEqual(tangent(3, 1, 6) + 6, 42)
        values = fixed_plane()
        self.assertEqual(values, [8, 2, -2, -4])
        self.assertEqual(sum((-1)**i*n for i, n in enumerate(values)), 8)


if __name__ == '__main__':
    unittest.main()
