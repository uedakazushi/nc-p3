"""Incidence, contact, projection and weight on the two families of planes."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_contact import (
    GRAM, PROJECTION, Q, V, binary_discriminant, contact, incidence,
    pole, residual, rulings, wedge,
)


class OcticContact(unittest.TestCase):
    def test_two_rulings(self):
        (a, b, c, d, h, k), w, z = rulings()
        self.assertEqual(pole(z), 0)
        self.assertEqual((z.T*GRAM*z)[0].expand(), 0)
        self.assertEqual((incidence()+(a-c)*(b-d)).expand(), 0)
        self.assertEqual((residual()-incidence()).expand(), 0)

    def test_contact(self):
        (_, _, _, _, h, k), w, _ = rulings()
        self.assertEqual((contact()-pole(w)**2).expand(), 0)
        self.assertEqual(PROJECTION*V, sp.zeros(5, 1))
        self.assertEqual(Q.rank(), 5)
        self.assertNotEqual(contact().diff(k), 0)

    def test_dual_planes(self):
        _, w, z = rulings()
        # In the ordered wedge bases, GRAM is the annihilator operation.
        self.assertEqual((GRAM*w).T*GRAM*(GRAM*z), w.T*GRAM*z)
        self.assertEqual(GRAM*V, V)
        self.assertEqual(pole(GRAM*z), 0)

    def test_projection(self):
        a, b, c, h, k = sp.symbols('a b c h k')
        e, f, g, j = sp.eye(4).columnspace()
        p = wedge(e, f)
        source = wedge(e+a*f, g+b*j+h*e+k*f)
        self.assertEqual((source-pole(source)*p).expand(), wedge(e+a*f, g+b*j))
        self.assertEqual((source-pole(source)*p+p*c-pole(p*c)*p).expand(),
                         wedge(e+a*f, g+b*j))

    def test_discriminant_character(self):
        r, s, t, u = sp.symbols('r s t u')
        m = sp.Matrix([[r, s], [t, u]])
        v = sp.Matrix([[1, 0], [0, 1], [1, 1], [1, -3]])
        self.assertNotEqual(binary_discriminant(v), 0)
        self.assertEqual(binary_discriminant(v*m).factor(),
                         (m.det()**12*binary_discriminant(v)).factor())

    def test_double_root(self):
        h = sp.Symbol('h')
        v = sp.Matrix([[1, 0], [0, 1], [1, 1], [1, 1+h]])
        self.assertEqual(binary_discriminant(v).expand(), (h**2*(1+h)**2).expand())


if __name__ == '__main__':
    unittest.main()
