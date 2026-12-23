"""Recovery at the node and cusp, including forms with no rational smooth point."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

from sympy import I, Matrix, Rational, eye, kronecker_product

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    from sklyanin_boundary import Field, Outside, Z, _node, recognize
    from sklyanin_model import Model
    from verify_sklyanin_boundary import twisted


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class BoundaryTests(unittest.TestCase):
    def test_order_two_embedded_equation(self):
        frame = eye(4)[:, [3, 0, 1, 2, 3]]
        graph = [sum((kronecker_product(frame[:, i], frame[:, n-i])
                      for i in range(5) if 0 <= n-i < 5), Matrix.zeros(16, 1))
                 for n in range(9)]
        k = Matrix.hstack(*graph)
        e = eye(16)
        # On the reduced graph plus the two vertices only the first equation survives.
        reduced = k.row_join(e[:, 2]-e[:, 8])
        full = reduced.row_join(e[:, 7]-e[:, 13])
        self.assertEqual([q.rank() for q in (k, reduced, full)], [8, 9, 10])
        r = Matrix.hstack(*full.T.nullspace()).T
        self.assertEqual(_node(r, frame, frame, Field(), None).order, 8)
        # Keep the same pure curve and isolated pairs. Change the last linear condition.
        extra = e[7, :]-e[0, :]-e[10, :]
        self.assertTrue((extra*reduced).is_zero_matrix)
        bad = r.as_mutable()
        bad[0, :] += extra
        self.assertEqual(bad.rank(), 6)
        with self.assertRaisesRegex(Outside, 'normalized nodal equations'):
            _node(bad, frame, frame, Field(), None)
        with self.assertRaises(Outside):
            recognize(bad)

    def test_norm_obstruction(self):
        x, y = (recognize(twisted(c, -1)) for c in (1, -1))
        self.assertEqual(x.geometric_key, y.geometric_key)
        self.assertEqual(x.rational_counts(), (8, 5))
        self.assertEqual(len(y.rational_maps(y)), 8)
        self.assertEqual(x.rational_maps(y), [])
        # The same geometric key with real quadratic or split tangents.
        for p in (Model(-3, -2, 0), Model(-27, -6, 0)):
            a = recognize(p.edges[0])
            self.assertEqual(x.geometric_key, a.geometric_key)
            self.assertEqual(x.rational_maps(a), [])

    def test_rational_shifts(self):
        for p in (Model(-3, 7, 18), Model(-3, Rational(1, 4), Rational(-9, 8)),
                  Model(-27, 10, 28)):
            a, b = map(recognize, p.edges)
            self.assertEqual(a.geometric_key, b.geometric_key)
            self.assertEqual(a.rational_period, p.rational_period)
            self.assertEqual(bool(a.rational_maps(b)), p.rational_period == 1)
        self.assertEqual(recognize(twisted(-1, I)).rational_counts(), (4, 0))

    def test_cusp_maps(self):
        x, y = Model(0, 1, 1).edges
        g = Matrix([[0, 2, 1, 0], [1, 2, -1, 3], [2, 0, 0, 1], [1, 1, 0, 1]])
        self.assertNotEqual(g.det(), 0)
        x = x*kronecker_product(g, g.T)
        a, b = map(recognize, (x, y))
        self.assertEqual(a.geometric_key, ('cusp',))
        ((l, r),) = a.rational_maps(b)
        self.assertEqual(x.col_join(y*kronecker_product(l, r)).rank(), 6)

    def test_quadratic_field(self):
        f = Field(Rational(-1))
        self.assertEqual(set(f.fourth_roots(1)), {1, -1, Z, -Z})
        self.assertEqual(set(f.square_roots(2*Z)), {1+Z, -1-Z})
        self.assertEqual(f.fourth_roots(2), ())
        self.assertEqual(f.ratio(1, 1+Z), (1-Z)/2)
        with self.assertRaises(ZeroDivisionError):
            f.ratio(1, 1+Z**2)
        self.assertEqual(Field().square_roots(-1), ())

    def test_reject_other_input(self):
        for p in (Model(1, 0, 0), Model(0, 0, 2)):
            with self.assertRaises(Outside):
                recognize(p.edges[0])
        with self.assertRaises(Outside):
            recognize(eye(16)[:6, :])
        with self.assertRaises(ValueError):
            recognize(Matrix.zeros(6, 16))
