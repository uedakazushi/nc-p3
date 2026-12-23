"""Exact inverse of the septic chart, including boundary and rejection examples."""
from importlib.util import find_spec
from pathlib import Path
import json
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import sympy as sp
    from component_charts import bracket, word
    from septic_inverse import (Outside, compare, describe, graded_sizes, limits,
                                orbit_key, ordered_edge, recover, representative)
    from septic_rational import Septic
    from verify_septic_inverse import frames


def transform(edge):
    outer, change = frames()
    return outer*edge*change


def nonsplit(mu, values):
    """Express a conjugate pair of eigenletters in a rational horizontal frame."""
    left = sp.eye(4)
    left[:2, :2] = sp.Matrix([[1, 1], [1/mu, -1/mu]])/2
    right = left*sp.diag(1, 1, 1, 1/mu)
    F, G, D = (sp.kronecker_product(left, right)*ordered_edge(values)[:, 3:]).columnspace()
    return sp.Matrix.hstack(bracket(0, 1), bracket(0, 2), bracket(1, 2),
                            F+G, mu*(F-G), mu*D).applyfunc(sp.expand)


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class SepticInverseTests(unittest.TestCase):
    def test_nonsplit_on_open_locus(self):
        for params in [(0, 1, 2, 0), (1, 1, 2, 1, 1), (0, 1, -1, 0, 1),
                       (1, 3, 9, 4, 5), (2, 4, '2/5', '-1/3')]:
            z = Septic.chart(params, '3/7')
            edge = transform(z.edge())
            point = recover(edge)
            y, left, right = point.rational()
            self.assertTrue(z.equivalent(y, rational=True))
            self.assertTrue(sp.expand(point.mu**2/z.n).is_Rational)
            self.assertTrue(sp.sqrt(sp.expand(point.mu**2/z.n)).is_Rational)
            self.assertEqual((sp.kronecker_product(left, right)*y.edge()).row_join(edge).rank(), 6)
            self.assertEqual(len(limits(point.values)), 1)
            data = describe(point, frames=True)
            json.dumps(data)
            restored = recover(representative(*data['geometric_key']))
            self.assertTrue(compare(restored, point)['geometric_isomorphism'])
            self.assertEqual(data['geometric_period'], z.period())
            self.assertEqual(data['rational']['rational_period'], z.period(rational=True))
            self.assertEqual(data['twist_cliques'], (2,) if z.period() == 1 else ())
            self.assertTrue(compare(point, recover(z.edge()))['rational_isomorphism'])

    def test_same_geometric_orbit_different_rational_class(self):
        params = (1, 1, 2, 1, 1)
        a = recover(Septic.chart(params).edge())
        b = recover(transform(Septic.chart(params, 7).edge()))
        self.assertEqual(compare(a, b), dict(geometric_isomorphism=True, specializes_to=True,
                                            rational_isomorphism=False))

    def test_nonsplit_boundary(self):
        for mu in (sp.sqrt(2), sp.I):
            for j in (0, 1):
                v = (1+j*mu, 0, 1-j*mu, 0, 1, -1, mu, 1)
                edge = nonsplit(mu, v)
                point = recover(transform(edge))
                self.assertIsNone(point.rational())
                self.assertEqual(orbit_key(v), orbit_key(point.values))
                back = representative(*orbit_key(v))
                self.assertTrue(all(x.is_Rational for x in back))
                self.assertEqual(orbit_key(v), orbit_key(recover(back).values))
                self.assertEqual(describe(point)['geometric_period'], 1+j)
                self.assertEqual(len(limits(point.values)), 3)
                self.assertTrue(compare(recover(edge), point)['geometric_isomorphism'])

    def test_period_drop_on_every_subcase(self):
        for d, e in ((0, 0), (1, 0), (0, 1), (1, 2), (-4, 1)):
            v = (1, 0, 8, 0, d, e, 1, 1)
            point = recover(ordered_edge(v))
            data = describe(point)
            json.dumps(data)
            self.assertEqual(data['geometric_period'], 1+int(d**3+64*e**3 != 0))
            self.assertEqual([x['geometric_period'] for x in data['proper_limits']], [1, 1])
            self.assertEqual([x['bell_intersection'] for x in data['proper_limits']], [True, False])

    def test_half_plane_and_cone(self):
        first = recover(ordered_edge((0, 1, 0, 0, 2, 0, 1, 1)))
        last = recover(ordered_edge((0, 1, 0, 0, 8, 0, 2, 0)))
        self.assertTrue(compare(first, last)['specializes_to'])
        self.assertFalse(compare(last, first)['specializes_to'])
        other = recover(ordered_edge((0, 1, 0, 0, 3, 0, 1, 0)))
        self.assertFalse(compare(first, other)['specializes_to'])
        diamond = limits((1, 1, 0, 0, 0, 0, 1, 0))
        self.assertEqual(len(diamond), 4)
        self.assertTrue(all(graded_sizes(x) for x in diamond))
        self.assertNotIn(orbit_key(diamond[1]), set(map(orbit_key, limits(diamond[2]))))

    def test_geometric_key_rejections_and_minimal_support(self):
        self.assertEqual(orbit_key(recover(representative(64, [])).values), (64, ()))
        for mask, v in [(-1, []), (0, []), (4, []), (68, []), (64, [1]),
                        (255, [0]*10), (255, [2]*9+[0]), (82, [1])]:
            with self.subTest(mask=mask), self.assertRaises(ValueError):
                representative(mask, v)

    def test_rejections(self):
        base = ordered_edge((0, 0, 0, 0, 0, 0, 1, 0))
        with self.assertRaises(ValueError):
            recover(base[:8, :])
        with self.assertRaises(Outside):
            recover(sp.zeros(16, 6))
        with self.assertRaises(Outside):
            recover(sp.Matrix.hstack(*(bracket(i, j) for i in range(4) for j in range(i+1, 4))))
        ore = base.copy()
        for i in range(3):
            ore[:, 3+i] = bracket(3, i)-word(i, i)
        with self.assertRaisesRegex(Outside, 'xy'):
            recover(transform(ore))
        with self.assertRaisesRegex(Outside, 'norm'):
            recover(transform(Septic.chart((0, 2, 2, 0, 1)).edge()))
        wrong = base.copy()
        wrong[:, 3] += word(0, 2)
        with self.assertRaisesRegex(Outside, 'quadrics'):
            recover(transform(wrong))
        wrong = base.copy()
        wrong[7, 4] = 2
        with self.assertRaisesRegex(Outside, 'trace-zero'):
            recover(transform(wrong))


if __name__ == '__main__':
    unittest.main()
