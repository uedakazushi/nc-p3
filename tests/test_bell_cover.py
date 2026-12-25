"""Cross ratios, Kummer branch loci and the two reducible fibers."""
from unittest import TestCase

from sympy import discriminant, expand, factor

from computations.bell_cover import U, V, collisions, cover, ratios, s, t


class EllipticDiscriminant(TestCase):
    def test_two_projections(self):
        h = cover()
        self.assertEqual(expand(discriminant(h, s)-(t*t+U**2)**2+4*V**2*t*t), 0)
        self.assertEqual(expand(discriminant(h, t)-(s*s+V**2)**2+4*U**2*s*s), 0)

    def test_partition(self):
        self.assertEqual(ratios(), {factor((U-1)**2), factor(1/(U-1)**2)})

    def test_nodal_fibers(self):
        two, four = collisions()
        self.assertEqual(expand(two-s*(t*t+4-s*t)), 0)
        self.assertEqual(expand(four-s*(t*t+4)), 0)
