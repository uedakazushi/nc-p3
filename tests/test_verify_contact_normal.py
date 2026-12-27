"""Exact checks for the two commuting elliptic quotient candidates."""
import unittest

from computations.verify_contact_normal import branches, determinant, reciprocity


class TestContactNormal(unittest.TestCase):
    def test_determinant(self):
        self.assertEqual(determinant(), 0)

    def test_reciprocity(self):
        self.assertEqual(reciprocity(), (0,)*4)

    def test_branches(self):
        self.assertEqual(branches(), (0,)*6)
