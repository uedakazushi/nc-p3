"""The parity test, the boundary index and the rational orthogonal action."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from quantum_transcendental import GRAM, BASIS, cosets, index


class PeriodTest(unittest.TestCase):
    def test_parity(self):
        self.assertEqual(cosets(), [(0, (0, 0, 0)), (6, (0, 1, 0))])

    def test_index(self):
        self.assertEqual(BASIS.T*GRAM*BASIS, sp.Matrix([[0, 0, -4], [0, 2, 0], [-4, 0, 0]]))
        self.assertEqual(index(), (32, 16))

    def test_conic(self):
        a, b, c, d, x, y, z = sp.symbols('a b c d x y z')
        g = sp.Matrix([[a, b], [c, d]])
        m = sp.Matrix([[x, z], [z, y]])
        n = g*m*g.T
        self.assertEqual((n.det()-m.det()*g.det()**2).expand(), 0)
        v = sp.Matrix([x, z, y])
        self.assertEqual((v.dot(GRAM*v)+2*m.det()).expand(), 0)
