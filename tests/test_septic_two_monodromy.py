from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_monodromy import a, s, t, polynomials, formula, divisors


class SepticMonodromy(unittest.TestCase):
    def test_discriminant(self):
        self.assertEqual(formula(), 0)

    def test_parities(self):
        self.assertEqual(divisors(), sp.eye(9))

    def test_irreducible(self):
        for f in polynomials(a, s, t):
            self.assertTrue(sp.Poly(f, a, s, t).is_irreducible)


if __name__ == "__main__":
    unittest.main()
