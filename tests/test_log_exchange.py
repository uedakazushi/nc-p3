import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_exchange import contact, contraction, curve, cusp, expand, factor, q, x, y, z


class Exchange(unittest.TestCase):
    def test_cayley(self):
        self.assertEqual(contraction(), (0, 0, 0, 0))

    def test_cusp(self):
        self.assertEqual(cusp(), x*(9*x-32*y)**3)
        d = 512*z+144*x*y-128*y**2-27*x**2
        self.assertEqual(expand(1024*curve()-d**2+cusp()), 0)
        self.assertEqual(curve().subs({x: 64, y: 18, z: -27}), 0)

    def test_contact(self):
        self.assertEqual(factor(curve().subs(z, 0)), -4*y**3*(x-4*y))
        self.assertEqual(contact(), -27*q-4)


if __name__ == "__main__":
    unittest.main()
