"""Three involutions, the nodal octic, fiber orders and a primitive section."""
import unittest
from sympy import Poly, Rational, discriminant, expand
from computations import quantum_critical_elliptic as curve


class CriticalK3(unittest.TestCase):
    def test_opposite_edges(self):
        curve.verify_quotient()

    def test_fibers(self):
        self.assertEqual(curve.verify_fibers(), [2, 4, 4, 8])

    def test_octic(self):
        d = curve.residual()
        self.assertEqual(d.degree(), 8)
        self.assertTrue(d.is_sqf)
        self.assertNotEqual(d.eval(-1)*d.eval(0), 0)
        self.assertEqual(Poly(discriminant(curve.cubic(curve.X), curve.X),
                              curve.R).degree(), 16)

    def test_finite_model(self):
        self.assertTrue(curve.modulo_residual(7).is_sqf)
        self.assertFalse(curve.modulo_residual(11).is_sqf)

    def test_section(self):
        a, b = curve.height_and_discriminant()
        self.assertEqual((a, b), (Rational(2, 3), 24))
        self.assertEqual(expand(curve.A**2 - 64*curve.L - (1-8*curve.R)**3), 0)
