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


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class MarkedReflectionTests(unittest.TestCase):
    def round_trip(self, w):
        triple, g, h, scale = rf.marked_triple(w)
        change = sp.kronecker_product(g, h)
        self.assertTrue(scale and g.det() and h.det())
        self.assertEqual(change.T*triple.tensor()*change, scale*w)
        return triple

    def test_all_length_partitions_and_shift(self):
        blocks = [((1, 1, 1, 1), (2, 1, -1, -1)), ((1, 1, 2), (3, -2, 0)),
                  ((2, 2), (0, 1)), ((1, 3), (1, 0)), ((4,), (1,)), (('xy',), (1,))]
        types = [rf.local_product(*data) for data in blocks]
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


if __name__ == '__main__':
    unittest.main()
