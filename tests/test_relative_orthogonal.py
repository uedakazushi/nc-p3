"""Check the split rank eleven model, its discriminant and Lie span."""
from unittest import TestCase

from sympy import eye, zeros

from computations.relative_orthogonal import dimensions, lattice, operators


class OrthogonalGenerators(TestCase):
    def test_lattice(self):
        gram = lattice()
        self.assertEqual(gram.det(), -1024)
        self.assertTrue((-gram[4:, 4:]).is_positive_definite)

    def test_discriminant_action(self):
        gram = lattice()
        dual = gram.inv()
        for block in operators(gram):
            for d in block:
                self.assertEqual(d**3, zeros(11))
                u = eye(11)+d+d**2/2
                self.assertEqual(u.T*gram*u, gram)
                self.assertTrue(all(x.is_integer for x in u))
                self.assertTrue(all(x.is_integer for x in (u-eye(11))*dual))

    def test_span(self):
        self.assertEqual(dimensions(lattice()), (9, 9, 55))
