"""Triangle reciprocity and double-sixes avoiding a line."""
import unittest

from sympy import expand

from computations.verify_ore_tritangent import (
    A, B, C, centre, pairing, pencil, polynomial, reciprocal, sixers,
)


class Tritangent(unittest.TestCase):
    def test_pencil(self):
        self.assertEqual(expand(4*pencil().det()+polynomial(A, B, C)), 0)

    def test_pairing(self):
        self.assertEqual(pairing(), 0)

    def test_reciprocal(self):
        self.assertEqual(reciprocal(), 0)

    def test_centre(self):
        self.assertEqual(centre(), 0)

    def test_sixers(self):
        self.assertEqual(sixers(), 20)
