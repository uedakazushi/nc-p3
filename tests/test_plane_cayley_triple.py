from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_triple import verify, triple, grad, hessian, cubic, form


class TripleTest(unittest.TestCase):
    def test_forms(self):
        self.assertEqual(verify(), [6, 6, 6])
        self.assertEqual(verify((2, 4, 7, 5, 23, 61)), [6, 6, 6])

    def test_leaves(self):
        obs = triple()
        for i in range(3):
            x, dx = obs[i]
            self.assertEqual(cubic(x), 0)
            self.assertEqual(grad(x).T*dx, sp.zeros(1, 6))
            self.assertNotEqual(hessian(x).det(), 0)
            m = form(obs[i], obs[(i+1) % 3])
            self.assertEqual(m, form(obs[i], obs[(i+2) % 3]))
            self.assertEqual(m[:3, :3], sp.zeros(3))
            self.assertEqual(m[3:, 3:], sp.zeros(3))

    def test_excluded_lines(self):
        (x, _), (y, _), _ = triple((2, 3, 5, 4, 7, 13))
        self.assertEqual(grad(x).dot(y), 0)
        self.assertEqual(grad(y).dot(x), 0)
        _, _, (z, _) = triple((2, 3, 5, 4, 9, 19))
        self.assertNotEqual(z, sp.zeros(5, 1))
        self.assertEqual(hessian(z).det(), 0)
