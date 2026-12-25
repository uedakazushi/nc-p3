"""Check the two product tables and orbit and total differentials."""
from unittest import TestCase

from sympy import Rational, expand, symbols

from computations.relative_quartet import PAIRS, example, products


class QuartetTest(TestCase):
    def test_tables(self):
        x, y, t = symbols("x y t")
        target = [1, x, x**2, x**3, x**4, y, x*y, x**2*y]
        for torsion in (False, True):
            basis = [1, x, y, y/x if torsion else x**2]
            table = products(t, torsion)
            for col, (i, j) in enumerate(PAIRS):
                f = expand(basis[i]*basis[j]*(x if torsion else 1))
                g = f.subs(y**2, x*(x**2 + t*x - 1))
                self.assertEqual(expand(g - table[:, col].dot(target)), 0)

    def test_ranks(self):
        matrix = example()
        for m in [matrix[:24, :], matrix[24:, :]]:
            self.assertEqual(m[:, 13:].to_DM().rank(), 15)
            self.assertEqual(m.to_DM().rank(), 24)
        self.assertEqual(matrix.to_DM().rank(), 43)

    def test_minor(self):
        matrix = example()
        expected = Rational(-1188102538490092579783, 506195646208)
        self.assertEqual(Rational(matrix[:43, :].to_DM().det()), expected)
