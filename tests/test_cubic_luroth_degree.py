from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from cubic_luroth_degree import ranks, pf_test, orbit


class CubicLurothDegree(unittest.TestCase):
    def test_submersion(self):
        self.assertEqual(ranks(), (10, 15))

    def test_norm_character(self):
        p, err = pf_test()
        t = sp.Symbol('t')
        self.assertEqual(err, 0)
        self.assertEqual(p.subs(t, 0), 0)
        self.assertNotEqual(p.diff(t).subs(t, 0), 0)

    def test_even_sets(self):
        a, b, c = map(orbit, (0, 3, 15))
        self.assertEqual(list(map(len, (a, b, c))), [1, 28, 35])
        self.assertEqual(a | b | c, {i for i in range(128) if i.bit_count() % 2 == 0})
        self.assertEqual([(m, 54//m) for m in (1, 36) if 54 % m == 0], [(1, 54)])
