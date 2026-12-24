from pathlib import Path
import sys
import unittest

from sympy import Rational, cancel

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_pentagon import (  # noqa: E402
    X, Y, a, b, critical_value, invariants, parameter, quotient_relations,
    radical_data, sextic, t,
)


class TestReflectionPentagon(unittest.TestCase):
    def test_k3_radical(self):
        disc, norm, residue = radical_data()
        self.assertEqual((disc, norm), (48, -Rational(8, 3)))
        self.assertEqual(residue[1:11], [2, 1, 0, 2, 1, 1, 2, 0, 1, 2])

    def test_dihedral_quotient(self):
        self.assertEqual(quotient_relations(), (0, 0, 0))

    def test_sextic(self):
        i2, i6, i10 = invariants(sextic)
        self.assertEqual(i2, 2592000)
        self.assertEqual((i6/i2**3).expand(), -Rational(288, 125)*(32*a**3+343))
        self.assertEqual(cancel(i10-12800000*(a**3-27)**2), 0)
        self.assertEqual(parameter(sextic), a**3)
        nodes = (X**2-X-1)**2*(5*X**2-2*X+1)
        self.assertEqual((sextic.subs({a: 3, Y: 1})-nodes).expand(), 0)

    def test_change_of_coordinates(self):
        for alpha in (0, 1, 3):
            f = sextic.subs(a, alpha)
            g = 7*f.subs({X: X+2*Y, Y: 3*X+Y}, simultaneous=True)
            self.assertEqual(parameter(g.expand()), alpha**3)
        with self.assertRaises(ValueError):
            parameter(Y**6-4*X**5*Y)

    def test_four_sheets(self):
        derivative, value = critical_value()
        self.assertEqual(cancel(derivative+(1+b*t)**2*(b*t+4)/t**5), 0)
        self.assertEqual(-256*value/27, b**4)
        self.assertEqual((4*value/27-2).expand(), -b**4/64-2)


if __name__ == "__main__":
    unittest.main()
