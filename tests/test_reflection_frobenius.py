"""Pointed triples, including nonreduced cases. Requires requirements-symbolic.txt."""
from importlib.util import find_spec
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import sympy as sp
    from indexed_comparison import rotate
    import reflection_frobenius as rf


def examples():
    blocks = [((1, 1, 1, 1), (2, 1, -1, -1)), ((1, 1, 2), (3, -2, 0)),
              ((2, 2), (0, 1)), ((1, 3), (1, 0)), ((4,), (1,)), (('xy',), (1,))]
    return [rf.local_product(*data) for data in blocks]


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class MarkedReflectionTests(unittest.TestCase):
    def round_trip(self, w):
        triple, g, h, scale = rf.marked_triple(w)
        change = sp.kronecker_product(g, h)
        self.assertTrue(scale and g.det() and h.det())
        self.assertEqual(change.T*triple.tensor()*change, scale*w)
        return triple

    def test_all_length_partitions_and_shift(self):
        types = examples()
        t = rf.chart(rf.SAMPLE).t
        for i, j in product(range(6), repeat=2):
            with self.subTest(i=i, j=j):
                tr = rf.Triple(types[i], types[j], t)
                w = tr.tensor()
                self.assertEqual(rotate(tuple(w), 1),
                                 tuple(-tr.shift().tensor()))
                self.assertEqual(tr.shift().shift().t, t)
                self.round_trip(w)
        with self.assertRaisesRegex(ValueError, 'distinct'):
            types[0].weight_frame()
        for f in types[1:]:
            with self.assertRaisesRegex(ValueError, 'etale'):
                f.weight_frame()

    def test_weights_unchanged_under_marked_frame_change(self):
        tr = rf.chart(rf.SAMPLE)
        self.assertEqual(tr.parameters(), rf.SAMPLE)
        g = sp.Matrix([[2, 1, 0, -1], [0, 3, 1, 0], [0, 1, 0, 2], [0, 0, 2, 1]])
        h = sp.Matrix([[-1, 1, 1, 2], [0, -4, 0, 3], [0, 1, 1, 0], [0, 1, 2, 1]])
        a = sp.kronecker_product(g, h)
        moved = -sp.Rational(5, 11)*a.T*tr.tensor()*a
        self.assertEqual(self.round_trip(moved).parameters(), rf.SAMPLE)
        other = rf.Triple(tr.u, tr.v, -3*tr.t)
        self.assertEqual(self.round_trip(other.tensor()).parameters(), rf.SAMPLE)
        self.assertEqual(tr.shift().parameters()[:6], rf.SAMPLE[3:6]+rf.SAMPLE[:3])
        self.assertEqual(self.round_trip(tr.shift().tensor()).parameters(), tr.shift().parameters())

    def test_invalid_marks_and_parameters(self):
        for values in [(), (1, 1, 0, *rf.SAMPLE[3:]), (*rf.SAMPLE[:6], *([0]*8))]:
            with self.assertRaises(ValueError):
                rf.chart(values)
        with self.assertRaises(ValueError):
            rf.local_product((3, 1), (1, 0))
        with self.assertRaisesRegex(ValueError, 'simple'):
            rf.marked_triple(sp.zeros(16))
        w = rf.chart(rf.SAMPLE).tensor()
        w[5, 14] += 1
        with self.assertRaises(ValueError):
            rf.marked_triple(w)
        with self.assertRaisesRegex(ValueError, 'commutator'):
            rf.recover_algebra(sp.eye(3), [sp.eye(3)]*3)

    def test_derivative_is_transverse(self):
        self.assertEqual(rf.differential_ranks(), (30, 44))

    def test_socles_and_cubic_evaluations(self):
        from finite_rank_recognition import evaluation_cubics, sparse
        types = examples()
        t = rf.chart(rf.SAMPLE).t
        strata = set()
        for i, j in product(range(6), repeat=2):
            with self.subTest(i=i, j=j):
                tr = rf.Triple(types[i], types[j], t)
                r = tr.edge()
                rel = [sparse(r[:, k]) for k in range(6)]
                cubic = [evaluation_cubics(rel, side).rank() for side in (False, True)]
                out = rf.recognize_triple(tr)
                self.assertEqual([k == 0 for k in out['failed_socles']], [k == 20 for k in cubic])
                if out['finite']:
                    strata.add(tuple(out['components']))
                else:
                    strata.add('positive' if out['regular'] else 'failure')
        self.assertEqual(strata, {('B',), ('B', 'W'), 'positive', 'failure'})

    def test_binary_obstruction_at_a_simple_mark(self):
        moments = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
        g = sp.Matrix(6, 6, lambda i, j: moments[i+j])
        y = [1+2**i+3*int(i == 8) for i in range(9)]
        extra = g.inv()*sp.Matrix(6, 4, lambda i, j: y[i+j])
        rel = sp.Matrix.hstack(*[sp.eye(6)[:, i:i+4] for i in range(3)], extra).T
        a = sp.eye(4)[:, [3, 0, 1, 2]]
        b = sp.Matrix.hstack(sp.Matrix([2, -3, 1, 0]), sp.eye(4)[:, [0, 2, 3]])
        m = sp.kronecker_product(a, b)
        w = m.T*rel*g*rel.T*m
        self.assertEqual(w.extract(rf.IDS, rf.IDS).det(), -62208)
        tr = self.round_trip(w)
        self.assertEqual(len(tr.parameters()), 14)
        out = rf.recognize_triple(tr)
        self.assertEqual(out, dict(regular=False, failed_socles=[0, 0], finite=True,
                                   axis_ranks=[8, 6], components=[]))
        self.assertEqual(rf.recognize(w), [])

    def test_two_central_marks(self):
        d = sp.Symbol('d', nonzero=True)
        l = d**2
        f = rf.local_product(('xy',), (1,))
        tr = rf.Triple(f, f, sp.diag(1, 1/l, 1))
        # The pullback uses the traceless first-edge coordinates.
        a = sp.diag(1, 1, l, 1)
        b = sp.diag(1, l, 1, 1)
        a[0, 3] = b[0, 3] = -sp.Rational(1, 3)
        c = sp.Matrix([[d, 0, 0, 1], [-d, 0, 0, 1], [0, 1, 0, 0], [0, 0, 1, 0]])
        e = sp.diag(1, 1, d, 1/d)*c
        changed = sp.kronecker_product(a*c.inv(), b*e.inv()).T*tr.edge()
        expected = sp.zeros(16, 6)
        for n, (i, j) in enumerate(((0, 1), (0, 2), (0, 3), (1, 2), (1, 3))):
            expected[4*i+j, n] = 1
            expected[4*j+i, n] = -1 if i == 0 else 1
        expected[11, 5] = expected[14, 5] = 1
        expected[5, 5] = -(d+1)/(4*l)
        expected[4, 5] = -1/(2*d)
        expected[0, 5] = -(d-1)/(4*l)
        basis = [1, 2, 3, 6, 7, 11]
        lift = changed[basis, :]
        self.assertTrue(all(sp.cancel(x) == 0 for x in expected*lift-changed))
        self.assertEqual(sp.cancel(lift.det()), sp.Rational(1, 8))

    def test_torus_presentation_and_relations(self):
        # K exists at l != 1. Work identically in s, where s^2 = 1-1/l.
        s, d = sp.symbols('s d', nonzero=True)
        l = 1/(1-s*s)
        eye = sp.eye(4)
        g = sp.diag(1, d, 1/d, 1)
        h = sp.diag(1, l, 1/l, 1)
        sign = sp.diag(1, -1, -1, 1)
        i = eye[:, [0, 2, 1, 3]]
        j = h.inv()*i
        k = sp.Matrix([[1, 0, 0, -1/l], [0, s, 0, 0], [0, 0, -s, 0], [1, 0, 0, -1]])
        n = sign*k
        f = rf.local_product(('xy',), (1,))
        tr = rf.Triple(f, f, sp.diag(1, 1/l, 1))
        a = sp.diag(1, 1, l, 1)
        b = sp.diag(1, l, 1, 1)
        a[0, 3] = b[0, 3] = -sp.Rational(1, 3)
        r = sp.kronecker_product(a, b).T*tr.edge()
        displayed = sp.zeros(16, 6)
        for index, terms in enumerate((
                {1: l, 7: -1}, {2: 1, 11: -1}, {3: 1, 15: -1, 6: 1, 9: l},
                {4: 1, 13: -1}, {8: l, 14: -1}, {12: 1, 15: -1, 6: 1, 9: l})):
            for row, coeff in terms.items():
                displayed[row, index] = coeff
        pivots = list(rf.IDS)
        projection = displayed*displayed[pivots, :].inv()

        def equal(x, y):
            self.assertTrue(all(sp.cancel(q) == 0 for q in x-y))

        equal(r, displayed)
        for left, right in ((g, g), (i, j), (k, n)):
            moved = sp.kronecker_product(left, right).T*r
            equal(moved, projection*moved[pivots, :])
        flip = [4*b+a for a, b in product(range(4), repeat=2)]
        moved = sp.kronecker_product(i, i).T*r[flip, :]
        equal(moved, projection*moved[pivots, :])
        equal(k*k, s**2*eye)
        equal(n*n, s**2*eye)
        equal(i*k*i, sign*k)
        equal(j*n*j, sign*n)
        equal(i*j*i, h*i)
        equal(i*i*i, h*j)
        equal(i*n*i, k)
        equal(i*k*i, n)
        for parameter in (1, 2):
            x = rf.Triple(f, f, sp.diag(1, sp.Rational(1, parameter), 1))
            self.assertEqual(rf.recognize_triple(x), dict(
                regular=True, failed_socles=[0, 0], finite=False))
            self.assertEqual(rf.tangent_and_orbit(x.tensor())[1], 59)


if __name__ == '__main__':
    unittest.main()
