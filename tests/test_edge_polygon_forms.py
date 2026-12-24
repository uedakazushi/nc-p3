"""Ordinary models over fields without a prescribed square root of -1."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

from sympy import I, Matrix, Rational, eye, kronecker_product, sqrt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from edge_polygon_forms import polygon_forms


class PolygonFormTests(unittest.TestCase):
    def test_parameters(self):
        for params in [(0, I, 0), (1, 0, I), (-I, I, 0), (2, 1, 0), (2, 5*I/4, 0.75)]:
            with self.assertRaises(ValueError):
                polygon_forms(*params)

    def test_without_i(self):
        a = sqrt(-2)
        x, y = polygon_forms(2, a, 1)
        for z in (x, y):
            self.assertEqual(z.shape, (6, 16))
            self.assertEqual(z.rank(), 6)
            for q in z:
                self.assertTrue(q.expand(complex=True).as_real_imag()[0].is_Rational)
                self.assertTrue((q.expand(complex=True).as_real_imag()[1]/sqrt(2)).is_Rational)
        self.assertEqual(x[0, 11], -a/2)
        self.assertGreater(Matrix.vstack(x, y).rank(), 6)

    @unittest.skipUnless(find_spec('flint'), 'requires python-flint')
    def test_split_model(self):
        from verify_edge_adjoint import polygon
        r = polygon(4, None, 8)
        k = eye(4)[:, [1, 2, 3, 0]]
        u = Matrix.diag(1, 1, -4, -4)*k
        f = Matrix.diag(1, 1/(2*I), -1, -1/(2*I))*k
        m = Matrix([[1, I, 1, I], [1/(2*I), -I/(2*I), 1, -I],
                    [1, I, -1, -I], [-1/(2*I), I/(2*I), 1, -I]])
        # v=2i gives w=1 and the following point of the conic.
        for q, g in zip(polygon_forms(2, 5*I/4, Rational(3, 4)), [f, k**2*f], strict=True):
            image = q*kronecker_product(m, u*g*m).T
            self.assertEqual(image.rank(), 6)
            self.assertEqual(Matrix.vstack(image, r).rank(), 6)
