"""The finite step of the rigidity argument and the square local parameter."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_prym_isogeny import (
    ROOTS, admissible, signed_permutations, project, evaluate, ratio,
)


class IsogenyTest(unittest.TestCase):
    def test_root_maps(self):
        self.assertEqual(len(ROOTS), 12)
        self.assertEqual(len(admissible()), 48)
        self.assertEqual(admissible(), signed_permutations())

    def test_quotients(self):
        a = (2, 3, 11, 17)
        b = (5, 19, 23, 61)
        for m in admissible():
            self.assertEqual(evaluate(m, a), evaluate(m, project(a)))
            self.assertEqual(evaluate(m, ratio(a, b)), ratio(evaluate(m, a), evaluate(m, b)))

    def test_local_model(self):
        z, h = sp.symbols('z h')
        self.assertEqual((z*(z-h)-(z-h/2)**2).expand(), -h*h/4)
        k = sp.Symbol('k', integer=True, positive=True)
        self.assertEqual(sp.Matrix([[1, 1], [0, 1]])**(2*k), sp.Matrix([[1, 2*k], [0, 1]]))
