"""Good reduction certificates. Install requirements-symbolic.txt."""
from importlib.util import find_spec
from itertools import product
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
READY = all(find_spec(pkg) is not None for pkg in ('flint', 'numpy', 'sympy'))
if READY:
    import numpy as np
    import sympy as sp

    import finite_rank_recognition as fr
    import residue_center as rc
    from verify_finite_rank_recognition import change, nodal, walsh_sample
    from verify_parallel_third_rectangle import third_rectangle
    from verify_positive_rank_recognition import singular_extension


@unittest.skipUnless(READY, 'requires python-flint, numpy and sympy')
class ResidueCertificateTests(unittest.TestCase):
    def test_direction_after_a_failed_cut_and_exact_fallback(self):
        d = third_rectangle(2, 3, 5)
        w = sp.Matrix(16, 16, [d.get(k, 0) for k in product(range(4), repeat=4)])
        self.assertEqual(rc.certify_by_reduction(w), (0, 0, 1, 0))
        with patch.object(fr, 'walsh', side_effect=AssertionError('rational fallback')):
            self.assertEqual(fr.recognize(w), ['W'])
        with patch.object(fr, 'certify_by_reduction', return_value=None), \
                patch.object(fr, 'walsh', wraps=fr.walsh) as rational:
            self.assertEqual(fr.recognize(w), ['W'])
            rational.assert_called_once()

    def test_good_and_bad_primes_and_scaling(self):
        w = walsh_sample()
        self.assertIsNone(rc.certify_by_reduction(w, 3))
        self.assertEqual(rc.certify_by_reduction(-w/53, 53), (0, 0, 0, 0))
        self.assertEqual(rc.certify_by_reduction(change(w)), (0, 0, 0, 0))
        self.assertIsNone(rc.certify_by_reduction(singular_extension()))
        self.assertIsNone(rc.certify_by_reduction(sp.zeros(16)))
        with patch.object(rc, 'np', None):
            self.assertIsNone(rc.certify_by_reduction(w))

    def test_rational_rank_guard(self):
        p = 65521
        w = sp.Matrix(16, 16, rc.primitive(walsh_sample()))
        other = w+p*sp.eye(16)
        self.assertEqual(w.rank(), 6)
        self.assertEqual(other.rank(), 16)
        self.assertTrue(all(a % p == 0 for a in other-w))
        self.assertIsNone(rc.certify_by_reduction(other, p))
        self.assertEqual(fr.recognize(other), 'outside-X')

    def test_residue_membership_is_not_component_membership(self):
        # The same positive certificate occurs on the intersection.
        w = nodal(-2)
        self.assertEqual(rc.certify_by_reduction(w), (0, 0, 0, 0))
        self.assertEqual(fr.recognize(w), ['B', 'W'])

    def test_dimensions_do_not_replace_the_socle_test(self):
        # A synthetic rank-one quotient of the eight rows with the same
        # number of free columns in both cases. One basis vector is killed
        # by every arrow in the first system.
        field = rc._Residue(53)
        prev = [None, np.array([[[1, 0], [0, 1], [0, 0], [0, 0]]], dtype=np.int64)]
        z = np.eye(8, dtype=np.int64)
        edges = np.pad(z[:7].reshape(7, 2, 4), ((0, 0), (0, 2), (0, 0)))
        self.assertIsNotNone(field.step(0, 2, prev, [edges], None, 1)[0])
        self.assertIsNone(field.step(0, 2, prev, [edges], [], 1)[0])
        # Keep column 7 free and identify column 0 with it. The surviving
        # images now involve two different last letters on the two vectors.
        edges[0, 1, 3] = -1
        self.assertIsNotNone(field.step(0, 2, prev, [edges], [], 1)[0])

    def test_input_and_integer_bound(self):
        for p in (0, 1, 15, 65537, False, 3.0):
            with self.subTest(prime=p), self.assertRaises(ValueError):
                rc.certify_by_reduction(sp.zeros(16), p)
        for w in (sp.eye(4), sp.sqrt(2)*sp.eye(16)):
            with self.assertRaises(ValueError):
                rc.certify_by_reduction(w)
        self.assertEqual(rc.CUT, tuple(sum(sum(word) == n for word in product(range(4), repeat=4))
                                       for n in range(14)))


if __name__ == '__main__':
    unittest.main()
