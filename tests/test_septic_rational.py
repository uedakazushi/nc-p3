"""Descent, periods and the rational septic section. Needs requirements-symbolic.txt."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import sympy as sp
    from component_charts import X, sym, word, tangent_and_orbit
    from indexed_comparison import primitive, rotate
    from septic_rational import Septic, VanishingPair, differential_ranks, rational_edge
    from verify_septic_bielliptic_forms import intersections
    from verify_septic_twist_classes import DELTA, V


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class SepticRationalTests(unittest.TestCase):
    def test_norm_and_relation_identity(self):
        c, m, theta, a, b, u, k = sp.symbols('c m theta a b u k')
        n = theta**2
        f, g = (c+theta*a)/2, (c-theta*a)/2
        d, e, t = (m+theta*b)/2, (theta*b-m)/2, theta*u
        p = dict(zip(V, (f, 1, g, 1, d, e, t, 1), strict=True))
        A, B = theta*(a+2*u), theta*(2*b-c*u)
        self.assertEqual(sp.expand(4*DELTA.as_expr().subs(p, simultaneous=True) -
                                  (B*B-c*A*B+(t*t-theta*a*t-2*m)*A*A)), 0)
        r, s, h, _ = X
        H = k*h*h+r*s
        F = word(3, 0)-word(0, 3)-sym(f*s*s+H)
        G = word(3, 1)+word(1, 3)-sym(g*r*r+H)
        D = word(3, 3)-sym(d*r*r+e*s*s+t*H)
        left = sp.eye(4)
        left[:2, :2] = sp.Matrix([[1, 1], [theta, -theta]])
        right = left*sp.diag(1, 1, 1, theta)
        pulled = sp.kronecker_product(left, right).T*rational_edge(c, m, n, a, b, u, k)
        diff = pulled[:, 3:]-sp.Matrix.hstack(F+G, theta*(F-G), theta*D)
        self.assertTrue(all(sp.cancel(x) == 0 for x in diff))

    def test_shift_identity_in_both_charts(self):
        c, m, n, b, u, k = sp.symbols('c m n b u k')
        flip = [4*j+i for i in range(4) for j in range(4)]
        for sign, z in ((1, b), (-1, (1+c*u)/2)):
            a = int(sign == 1)-2*u
            old = rational_edge(c, m, n, a, z, u, k)
            new = rational_edge(-c, m, n, sign*a, -sign*z, sign*u, -n*k)
            left = sp.diag(1, 1, 1, sign*n)
            left[:2, :2] = sp.Matrix([[0, -1], [sign*n, 0]])
            right = left*sp.diag(1, 1, 1, -sign/n)
            pulled = sp.kronecker_product(left, right).T*new[flip, :]
            diff = pulled[:, 3:]-old[:, 3:]*sp.diag(-n, sign*n, -sign*n)
            self.assertTrue(all(sp.cancel(x) == 0 for x in diff))

    def test_ordered_equivalence(self):
        z = Septic.ordered((1, 1, 0, 1, 3, 2, 1, 1))
        self.assertEqual(z, Septic.chart((1, 1, 9, '5/3', '1/3')))
        self.assertEqual(z, Septic.ordered((0, 1, 1, 1, -2, -3, -1, 1)))
        moved = Septic.ordered(('2/9', '2/25', 0, '3/25', '3/4', '2/9', '1/25', '25/6'))
        self.assertEqual(moved.kappa, sp.Rational(1, 25))
        self.assertTrue(z.equivalent(moved, rational=True))
        self.assertFalse(z.equivalent(z.shift()))
        self.assertTrue(z.equivalent(z.shift().shift(), rational=True))
        self.assertFalse(z.equivalent(Septic.chart(z.coordinates, 2), rational=True))
        self.assertTrue(z.equivalent(Septic.chart(z.coordinates, 2)))
        self.assertFalse(z.equivalent(Septic.chart((1, 1, 9, '1/3'))))
        self.assertEqual(Septic.ordered((0, 1, 0, 1, 1, 0, 0, 1)),
                         Septic.chart((0, 1, 4, 0)))

    def test_pure_and_excluded_parameters(self):
        for params in [(0, 2, 2, 0, 1), (3, 21, 7, '-1/2', 1)]:
            z = Septic.chart(params, 3)
            self.assertEqual(z.delta, 0)
            self.assertEqual(z.edge().row_join(sp.kronecker_product(*z.pure())).rank(), 6)
            with self.assertRaises(ValueError):
                z.window()
            with self.assertRaises(ValueError):
                z.period()
        with self.assertRaises(VanishingPair):
            Septic.ordered((0, 1, 0, 1, 0, 0, 0, 1))
        with self.assertRaisesRegex(ValueError, 'Outside'):
            Septic.ordered((0, 1, 0, 1, 0, 0, 1, 0))
        with self.assertRaises(ValueError):
            Septic.chart((0, 0, 0, 1))

    def test_witnesses(self):
        for params, delta, period in [((1, 1, 2, 1, 1), 1, 2), ((0, 1, 2, 0), sp.S.Half, 1)]:
            z = Septic.chart(params)
            self.assertEqual(z.delta, delta)
            self.assertEqual(z.period(), period)
            self.assertEqual(z.period(rational=True), 2)
            self.assertEqual(tangent_and_orbit(z.window()), (65, 60))
            self.assertEqual(differential_ranks(z), (30, 30+len(params)))

    def test_both_graded_fibres_and_nakayama(self):
        for params in ((0, 1, -1, 0, 1), (0, 1, -1, 0)):
            z = Septic.chart(params)
            self.assertEqual(z.period(rational=True), 1)
            eps = 1 if z.plus else -1
            for sign in (1, -1):
                g = z.graded(sign)
                self.assertEqual(g.rank(), 6)
                rows = [list(primitive(v)) for v in g.columnspace()]
                third = intersections(rows, rows, 2)
                self.assertEqual(len(third), 4)
                fourth, = intersections(third, third, 3)
                v = primitive(sp.Matrix(fourth))
                self.assertEqual(rotate(v, 3), tuple(eps*(-1 if i//64 == 2 else 1)*x
                                                      for i, x in enumerate(v)))


if __name__ == '__main__':
    unittest.main()
