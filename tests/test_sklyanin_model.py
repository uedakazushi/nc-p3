"""Polynomial representatives of the stable and singular pure-square quotient."""
from pathlib import Path
import sys
import unittest

from sympy import Matrix, Rational, diag, eye, kronecker_product

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from sklyanin_model import Model, relations


class SklyaninModelTests(unittest.TestCase):
    def test_quotient_and_scaling(self):
        for a, u, v in [(4, 2, 4), (0, 0, 3), (1, 0, 0), (-3, -2, 0),
                        (-3, 7, 18), (0, 1, 1), (1, 0, 3)]:
            p = Model(a, u, v)
            self.assertEqual(Model.from_quotient(*p.quotient).geometric_key, p.geometric_key)
            r = Rational(-2, 3)
            lifted = Model(a*r**4, u*r**2, v*r**3)
            self.assertEqual(lifted.geometric_key, p.geometric_key)
            self.assertEqual(lifted.rational_period, p.rational_period)
            left = diag(1, r**2, r**3, r**4)
            right = diag(1, r**2, r, r**2)
            row_weights = diag(*(r**k for k in (2, 3, 4, 4, 6, 5)))
            for x, y, pair in zip(p.edges, lifted.edges, [(left, right), (right, left)]):
                self.assertEqual(row_weights*x, y*kronecker_product(*pair))

    def test_unsplit_node(self):
        # Tangents over Q(sqrt(3)). The point z=3 is not twice a rational
        # point even after adding the unique nontrivial point of order two.
        p = Model(-3, 7, 18)
        self.assertEqual((p.kind, p.multiple_root, p.rational_period), ('node', 1, 2))
        self.assertEqual(Model(-3, 2, 2).rational_period, 1)
        self.assertEqual(Model(-3, -2, 0).record()['geometric_graded_classes'], 5)
        # Only the second square test succeeds, with nonzero v.
        q = Model(-3, Rational(1, 4), Rational(-9, 8))
        self.assertEqual((q.kind, q.u-q.multiple_root, q.rational_period), ('node', Rational(-3, 4), 1))
        self.assertEqual(Model(-3, -2, 0).rational_period, 1)

    def test_cusp_and_split_node(self):
        cusp = Model(0, 1, 1).record()
        self.assertEqual(cusp['embedded_length'], 3)
        self.assertEqual(cusp['isolated_length'], 1)
        self.assertEqual(cusp['indexed_projective_order'], 1)
        self.assertEqual(cusp['rational_period'], 1)
        p = Model(-27, 10, 28)
        self.assertEqual((p.kind, p.multiple_root), ('node', 3))
        self.assertEqual(p.rational_period, 2)
        self.assertEqual(p.record()['embedded_length'], 2)

    def test_pure_tensor(self):
        for u in range(-2, 3):
            first, _ = relations(-3*u*u, u, 0)
            self.assertEqual(first.rank(), 6)
            self.assertEqual((first[4, :]-u*first[3, :]+2*u**2*first[0, :]).reshape(4, 4).rank(), 1)
            with self.assertRaisesRegex(ValueError, 'pure tensor'):
                Model(-3*u*u, u, 0)
            with self.assertRaisesRegex(ValueError, 'pure tensor'):
                Model.from_quotient(3*u, 0, 0)
        with self.assertRaises(ValueError):
            Model(1, 2.1, 3)

    def test_cubic_intersections(self):
        for p in (Model(0, 0, 1), Model(1, 0, 0), Model(-3, 7, 18), Model(0, 1, 1)):
            a, b = p.edges
            for x, y in ((a, b), (b, a)):
                cubic = Matrix.vstack(kronecker_product(x, eye(4)), kronecker_product(eye(4), y))
                self.assertEqual(cubic.rank(), 44)
