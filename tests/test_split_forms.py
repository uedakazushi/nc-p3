"""Dependence on the ground field for ordinary split inputs."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import sympy as sp
    from split_forms import (cyclotomic_window, identify, information, jordan_form,
                             jordan_square)
    from split_graded import N, datum, nakayama, relations
    from split_inverse import Outside, recover
    from split_representatives import representative
    from verify_septic_inverse import frames


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class SplitFormsTests(unittest.TestCase):
    def test_nonsplit_jordan(self):
        move, change = frames()
        for a, b in [(1, 1), (1, 2), (3, 2)]:
            edge = jordan_form(-1, '7/4', a, b)
            p, square, _ = identify(edge*change)
            self.assertEqual(p, datum('jordan', -1, '7/4'))
            self.assertTrue(sp.sqrt(square/(a*a+b*b)).is_Rational)
            self.assertTrue(sp.sqrt(square/jordan_square(move*edge)).is_Rational)

    def test_two_jordan_labels(self):
        for e in (1, -1):
            for v in (2, -2):
                p = datum('jordan', e, v)
                r = jordan_form(e, v, 3, 4)
                self.assertEqual(r, relations(p))
                self.assertEqual(identify(r)[0], p)

    def test_isolated_orientation(self):
        f = sp.Matrix([[0, 0, 0, 2], [0, 0, -1, 0], [0, 3, 0, 0], [1, 0, 0, 0]])
        for a, b in [(0, 1), (1, 0), (1, 2), (1, -2)]:
            p = datum('isolated', a, b)
            act = sp.kronecker_product(f, f)
            self.assertEqual(identify(act*relations(p)), (p, None, f*nakayama(p)*f.inv()))

    def test_nonordinary(self):
        move, change = frames()
        for kind, v in [('isolated', None), ('jordan', None), ('extra', 1)]:
            e = move*representative(kind, v)*change
            self.assertEqual(recover(e), (kind, v))
            with self.assertRaises(ValueError):
                identify(e)

    def test_reject_other_classes(self):
        for kind, v in [('extra', 2), ('mixed', -2), ('mixed', 2)]:
            with self.assertRaises(Outside):
                identify(representative(kind, v))
        with self.assertRaises(Outside):
            jordan_square(representative('isolated'))

    def test_cyclotomic_examples(self):
        for j in (0, 2):
            w = cyclotomic_window(j, -1)
            self.assertEqual(w, cyclotomic_window(j, 3))
            r = w.T.rref()[0][:6, :].T
            self.assertEqual(identify(r), (('eighth', j), None, N))
            self.assertEqual(information(r)['linear_nakayama_order'], 8)

    def test_bad_parameters(self):
        with self.assertRaises(ValueError):
            jordan_form(-1, 1, 0, 0)
        with self.assertRaises(ValueError):
            cyclotomic_window(2, '3/2')
        with self.assertRaises(ValueError):
            cyclotomic_window(1, 2)
