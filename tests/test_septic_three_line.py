from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_three_line import auxiliary, collisions, cubic, d, eliminate, v, x


class SepticThreeLine(unittest.TestCase):
    def test_eliminate(self):
        self.assertEqual(eliminate(), 0)
        self.assertEqual(sp.expand(cubic(1, d, v)), 2*d)

    def test_discriminants(self):
        self.assertEqual(collisions(), (0, d**4*(2*d+1)**4))
        self.assertEqual(sp.factor(auxiliary(d, sp.Rational(1, 2))), (d-4)**2/16)
        self.assertEqual(sp.rem(auxiliary(d, v)-d*(2*v-1)**2, d*v*v-1, v), 0)

    def test_two_collisions(self):
        h = -sp.Rational(1, 2)
        self.assertEqual(sp.expand(cubic(x, h, 0)-x*x*(x-2)), 0)
        self.assertEqual(sp.expand(cubic(x, h, -4)-(x-2)**3), 0)


if __name__ == "__main__":
    unittest.main()
