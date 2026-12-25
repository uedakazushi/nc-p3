from itertools import product
from pathlib import Path
import sys
import unittest

from sympy import Poly, cancel

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_lifted_examples import (
    a, cubic, denominator, exceptional, fixed_polynomial, numerator,
    p, pencil, target_maps, translated, x, y, z,
)


class Example(unittest.TestCase):
    def test_maps(self):
        self.assertEqual(pencil.subs(y, -y), -pencil)
        self.assertEqual(cancel((pencil*translated()).subs(y**2, cubic)), 1)
        self.assertEqual(cancel((pencil**2).subs(y**2, cubic)
                                - numerator/denominator), 0)
        for u, v in product(target_maps(), repeat=2):
            self.assertEqual(cancel(u.subs(z, v)-v.subs(z, u)), 0)

    def test_quartic(self):
        self.assertEqual(Poly(numerator-z**2*denominator, x).degree(), 4)
        self.assertEqual(Poly(numerator, x).gcd(Poly(denominator, x)).degree(), 0)
        self.assertTrue(Poly(fixed_polynomial(), x).rem(Poly(x*x-a, x)).is_zero)

    def test_fixed(self):
        self.assertNotEqual(exceptional().subs({p: 5, a: 2}), 0)
        self.assertEqual(exceptional().subs({p: 1, a: 4}), 0)
        self.assertNotEqual(exceptional().subs({p: 1, a: 3}), 0)


if __name__ == "__main__":
    unittest.main()
