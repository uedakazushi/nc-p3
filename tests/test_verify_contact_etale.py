"""Isolated sections, half-divisors and exceptional Fricke marks."""
import unittest

from computations.verify_contact_etale import quotient, signed_values


class TestContactEtale(unittest.TestCase):
    def test_signed_values(self):
        self.assertEqual(list(signed_values()), [0]*27)

    def test_quotient(self):
        self.assertEqual(quotient(), (0,)*8)
