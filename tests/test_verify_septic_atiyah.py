"""Exact identities on the triangle and square loci."""
from math import prod
import unittest

from computations.verify_septic_atiyah import collisions, contact, obstruction, r


class TestSepticAtiyah(unittest.TestCase):
    def test_contact_values(self):
        w = prod(r)
        self.assertEqual(contact(), [6*w, -2*w, -2*w, -2*w])

    def test_obstruction(self):
        self.assertEqual(obstruction(), (7, 2))

    def test_colliding_pairs(self):
        self.assertEqual(collisions(), 12)
