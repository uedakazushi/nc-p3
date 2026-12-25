"""Check the open parameter and both types of collisions."""
from unittest import TestCase

from sympy import eye, zeros

from computations.bell_center import A, B, U, arms, clean, crossings, verify


class EndpointQuadrics(TestCase):
    def test_involutions(self):
        for t in crossings()+crossings(2)+crossings(double=True):
            self.assertEqual(clean(t*t), eye(4))
        self.assertNotEqual(arms(2).det(), 0)
        self.assertNotEqual(arms(double=True).det(), 0)

    def test_open_relations(self):
        top = [m[0, 1] for m in verify()]
        self.assertEqual(top, [A*(A*U-2*B), A*(A*U-2*B)/(U-1)])
        verify(opposite=True)

    def test_collisions(self):
        self.assertEqual(verify(double=True), [zeros(2), zeros(2)])
        bottom = [m[0, 0]**2 for m in verify(double=True, opposite=True)]
        self.assertEqual(bottom, [4*A**2*B**2]*2)
