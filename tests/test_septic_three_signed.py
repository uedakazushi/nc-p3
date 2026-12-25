from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_three_signed import auxiliary, cubic, d, genus, ratio, signed_norm, special, v, x


class SepticThreeSigned(unittest.TestCase):
    def test_discriminant_and_norm(self):
        disc, norm = signed_norm()
        self.assertEqual(sp.expand(disc+4*d*x*(x-1)**2*((x-1)**2+d*(2-x))), 0)
        self.assertEqual(sp.expand(norm-128*d**7*v**2*auxiliary(d, v)), 0)
        t = x/(x-1)
        self.assertEqual(sp.cancel(t*(t*t-t+1/d)-ratio(x, d)[1]/(4*d*d*(x-1)**4)), 0)

    def test_infinity(self):
        z = sp.Symbol("z")
        self.assertEqual(sp.limit(cubic(1+z/v, d, v), v, sp.oo).expand(),
                         d*z*z+2*d*z+2*d)

    def test_special(self):
        self.assertEqual(special(), (v*(v+4)*(v**2-2*v+3), v*(v+4),
                                     -2*x*x+x-sp.S.Half, 4, -2, 2))

    def test_genera(self):
        self.assertEqual(genus([2]*7), 37)
        self.assertEqual(genus([2]*4+[6]), 21)


if __name__ == "__main__":
    unittest.main()
