"""Elliptic pencil degeneracy and changes of the omitted mark."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from interpolation_pencil import evaluate
from pencil_poisson import affine_form, chow, extract, pfaffian, u
from pointed_split import missing


class PencilPoissonTests(unittest.TestCase):
    def test_chow(self):
        B = affine_form()
        self.assertEqual(sp.expand(pfaffian(B)), chow())
        self.assertEqual(sp.Poly(chow(), u).degree(), 5)
        self.assertEqual(sp.gcd(chow(), sp.diff(chow(), u)), 1)

    def test_simple_residue(self):
        self.assertEqual(affine_form()[2, 5], u)

    def test_ranks(self):
        self.assertEqual(affine_form().subs(u, 0).rank(), 4)
        self.assertEqual(affine_form().subs(u, 1).rank(), 6)

    def test_evaluation(self):
        B = affine_form()
        for n in (11, 12):
            for t in (0, 1, -2):
                self.assertEqual(B.subs(u, t), extract(n, t))

    def test_twelve_marks(self):
        E = sp.Matrix(evaluate(6, None))
        raw = E[:-1, :]*sp.Matrix.hstack(*E[-1, :].nullspace())
        pairs = raw*sp.Matrix([[1, 7], [2, 11], [3, 13], [5, 17], [7, 19]])
        vals = [x/y for x, y in pairs.tolist()]
        z = vals+[missing(E, vals, 11)]
        self.assertEqual(len(set(z)), 12)
        for i in range(12):
            self.assertEqual(missing(E, z[:i]+z[i+1:], i), z[i])


if __name__ == '__main__':
    unittest.main()
