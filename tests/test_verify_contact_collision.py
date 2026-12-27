"""Branch matching and the multiplicity factors of the critical polynomial."""

import unittest

from sympy import expand, symbols

from computations.verify_contact_collision import (
    binary_results, critical_result, matched_node,
)


class TestContactCollision(unittest.TestCase):
    def test_binary(self):
        self.assertEqual(binary_results(), (0, 0))

    def test_quartic(self):
        self.assertEqual(critical_result(), 0)

    def test_node(self):
        self.assertEqual(matched_node(), (0, 0))

    def test_equal_cubes(self):
        e, v = symbols("e v")
        s = v**2 - 32*v + 148 + 36*e**2 - 8*e**3
        q = s**2 + 64*(v-7-e**2)**3
        other = (v+6*e-2)**2 - 16*(e+1)**3
        self.assertEqual(expand(q-(v-6*e+2)**2*other), 0)
        self.assertEqual(expand(other.subs(v, 6*e-2)+16*e*(e-3)**2), 0)
        self.assertEqual(expand(-27+18*e**2+e**4-8*e**3-(e-3)**3*(e+1)), 0)
