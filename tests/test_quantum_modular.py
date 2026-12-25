"""Count the group and compare the level-four pole divisor."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from quantum_modular import unitary, action, modular
from quantum_gaussian import H


class ModularTest(unittest.TestCase):
    def test_unitary(self):
        self.assertEqual(len(unitary()), 96)
        for m in unitary():
            self.assertEqual((m.H*H*m-H).expand(), sp.zeros(2))

    def test_action(self):
        self.assertEqual(action(), (24, 16, 4))

    def test_degree(self):
        z = sp.Symbol('z')
        n, d = modular().as_numer_denom()
        self.assertEqual((sp.degree(n, z), sp.degree(d, z)), (24, 20))
        self.assertEqual(sp.Poly(d, z).monic().as_expr(), (z**4*(z**4-1)**4).expand())
