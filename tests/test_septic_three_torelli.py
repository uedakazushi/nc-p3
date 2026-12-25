from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_three_torelli import Y, auxiliary, branch_data, d, extension_form, ratio, v, x


class SepticThreeTorelli(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = sp.expand(extension_form())

    def test_origin_hyperplane(self):
        self.assertEqual(sp.expand(self.g.coeff(Y, 3)+128*d**7*v*v*auxiliary(d, v)), 0)
        num, den = ratio(x, d)
        self.assertEqual(sp.factor(sp.resultant(num, den, x)), 256*d**10*(d-4)**2)

    def test_infinity_and_zero(self):
        self.assertEqual(sp.expand(self.g.coeff(v, 8)-d**8*((d-1)**2-4*d*Y)), 0)
        self.assertEqual(self.g.coeff(v, 7).coeff(Y, 2), -32*d**9)
        self.assertEqual(sp.degree(self.g.subs({v: 0, d: -sp.Rational(1, 2)}), Y), 0)

    def test_normalization(self):
        disc, c = branch_data()
        self.assertEqual(disc, 64*d**7*(d-4)**4)
        self.assertEqual(c[1], 2)
        self.assertEqual(sp.cancel(2/(c[2]+1)), d)


if __name__ == "__main__":
    unittest.main()
