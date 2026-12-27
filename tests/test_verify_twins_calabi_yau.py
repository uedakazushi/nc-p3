"""Check the two elliptic blowups and the four independent divisor classes."""
import unittest
from sympy import symbols

from computations.verify_twins_calabi_yau import (
    blowup_coefficients,
    euler_terms,
    intersection,
)


class TestTwinsCalabiYau(unittest.TestCase):
    def test_ratio(self):
        f, n = symbols("F n")
        self.assertEqual(blowup_coefficients(), (-2*f, f*n, 2*f**3-f**2*n))

    def test_euler(self):
        first, second = euler_terms()
        self.assertEqual((first, second), (0, -4))
        self.assertEqual(-200+50*(first-second), 0)

    def test_gram(self):
        self.assertEqual(intersection().det(), -2500)
