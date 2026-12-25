from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from cubic_luroth_categories import MARK, normal, form, example, derivative, s, t


class CubicLurothCategories(unittest.TestCase):
    def test_affine_family(self):
        a, b = normal(sp.symbols('r:5'))
        self.assertEqual(sp.expand(t*form(a)-s*form(b)-form(MARK)**2), 0)

    def test_mark(self):
        self.assertEqual(example(), (True, (0, 0, 0), 10))

    def test_transverse(self):
        u, v = sp.symbols('r13 r22')
        self.assertIn(derivative(), (u-v, v-u))
