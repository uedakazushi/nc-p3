"""Tests for the normalized incidence data and its automorphisms."""
import unittest
from sympy import symbols

from computations.verify_contact_incidence import forbidden, spectrum, triangles


class TestContactIncidence(unittest.TestCase):
    def test_lattice(self):
        self.assertEqual(triangles(), (45, True, [1]*21))

    def test_spectrum(self):
        self.assertEqual(spectrum(), (True, 6, {9, 17}))

    def test_forbidden(self):
        polynomial, value = forbidden()
        self.assertEqual(polynomial, symbols('h')+12)
        self.assertEqual(value, 54000)
