"""The discriminant before and after collisions."""
from unittest import TestCase

from sympy import expand

from computations.bell_quaternion import A, B, C, D, U, verify


class EvenCorner(TestCase):
    def test_two_by_two(self):
        expected = 4*(U-1)*(C*D*(U**2*A**2+B**2)-A*B*((2-U)**2*C**2+D**2))
        self.assertEqual(expand(verify()-expected), 0)

    def test_one_collision(self):
        self.assertEqual(expand(verify(2)-4*D*((4*A**2+B**2)*C-A*B*D)), 0)

    def test_two_collisions(self):
        self.assertEqual(expand(verify(double=True)-(4*A**2+B**2)*C*D), 0)
