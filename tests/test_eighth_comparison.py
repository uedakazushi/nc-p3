"""Cubic recovery of the four geometric graded comparison lines."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import sympy as sp
    from eighth_comparison import character, compare_eighth, _other
    from split_forms import cyclotomic_window
    from split_graded import datum, N, relations
    from verify_eighth_comparison import _witness, verify_ideal
    from verify_split_forms import CHANGE, MOVE


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class EighthComparisonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.canonical = relations(datum('eighth', 0, 1, 0))
        cls.nontrivial = cyclotomic_window(0, 1).T.rref()[0][:6, :].T

    def test_comparison_spaces(self):
        verify_ideal()

    def test_character_coordinates(self):
        x = sp.Symbol('x')
        for r, deg in [(self.canonical, 1), (self.nontrivial, 4)]:
            data = character(r)
            def poly(name):
                return sp.Poly(sum(sp.Rational(c)*x**i for i, c in enumerate(data[name])),
                               x, domain=sp.QQ)
            p, q = poly('polynomial'), poly('generator')
            self.assertTrue(p.is_sqf)
            self.assertEqual({f.degree() for f, _ in p.factor_list()[1]}, {deg})
            self.assertTrue(p.compose(q).rem(p).is_zero)
            t = sp.Poly(x, x, domain=sp.QQ)
            h = q.compose(q).rem(p)
            self.assertEqual((h-t).gcd(p).degree(), 0)
            self.assertEqual(h.compose(h).rem(p), t)

    def test_rational_graded_witness(self):
        s = MOVE*relations(datum('eighth', 0, 3, 4))*CHANGE
        out = compare_eighth(self.canonical, s, matrices=True)
        self.assertTrue(out['rational_graded_isomorphism'])
        _witness(self.canonical, s, out)

    def test_only_indexed_witness(self):
        s = relations(datum('eighth', 0, 1, 2))
        out = compare_eighth(self.canonical, s, matrices=True)
        self.assertFalse(out['rational_graded_isomorphism'])
        self.assertTrue(sp.sqrt(sp.Rational(out['graded_square'])/5).is_Rational)
        _witness(self.canonical, s, out)

    def test_switch_character(self):
        s = _other(self.nontrivial, N, 0)
        out = compare_eighth(self.nontrivial, s, matrices=True)
        self.assertEqual(out['fixed_relations'], [0, 2])
        self.assertTrue(out['rational_indexed_isomorphism'])
        self.assertFalse(out['geometric_graded_isomorphism'])
        self.assertNotIn('graded_square', out)
        _witness(self.nontrivial, s, out)

    def test_nonsplit_quotient(self):
        out = compare_eighth(self.canonical, self.nontrivial, matrices=True)
        self.assertFalse(out['rational_indexed_isomorphism'])
        self.assertTrue(out['geometric_graded_isomorphism'])
        self.assertTrue(sp.sqrt(sp.Rational(out['indexed_square'])/17).is_Rational)
        self.assertNotIn('graded_square', out)
        _witness(self.canonical, self.nontrivial, out)

    def test_nonsplit_lines(self):
        s = cyclotomic_window(0, 3).T.rref()[0][:6, :].T
        out = compare_eighth(self.nontrivial, s)
        self.assertTrue(out['rational_indexed_isomorphism'])
        self.assertFalse(out['rational_graded_isomorphism'])
        self.assertTrue(sp.sqrt(sp.Rational(out['graded_square'])/17).is_Rational)
        self.assertNotIn('indexed_frames', out)

    def test_other_indexed_type(self):
        with self.assertRaises(ValueError):
            compare_eighth(self.canonical, relations(datum('jordan', 1, 2)))
