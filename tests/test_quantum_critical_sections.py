"""Verify the norm of the line and the discriminant form."""
import unittest
from sympy import Matrix
from computations import quantum_critical_sections as sections


class ThreeSections(unittest.TestCase):
    def test_line(self):
        sections.verify_sections()

    def test_height(self):
        det, h, _, _ = sections.invariants()
        self.assertEqual(det, 128)
        self.assertEqual(3*h, Matrix([[2, 0, 0], [0, 8, -4], [0, -4, 8]]))

    def test_component_groups(self):
        m = sections.gram()
        self.assertEqual(m[2:14, 2:14].det(), 36)
        self.assertEqual(m[2, 14:], Matrix([[1, 0, 0]]))
        self.assertEqual(m[4, 14:], Matrix([[0, 1, 1]]))

    def test_dual(self):
        _, _, group, d = sections.invariants()
        self.assertEqual(group, [4, 4, 8])
        self.assertEqual(d, Matrix([[-7, 0, 0], [0, -4, -2], [0, -2, -4]]))
