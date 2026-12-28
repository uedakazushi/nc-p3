"""One exact complete intersection model for the degree-eight branch locus."""
import unittest

from computations.verify_septic_branch_join import numerator, rank_and_square, z


class TestSepticBranchJoin(unittest.TestCase):
    def test_quartic_and_cubics(self):
        self.assertEqual(rank_and_square(), (36, 4, 4))

    def test_betti_numerator(self):
        self.assertEqual(numerator(), 1 - 2*z**2 - 4*z**3 + 9*z**4 - 4*z**5)

    def test_dimension_and_degree(self):
        h = (numerator() / (1 - z)**3).cancel()
        self.assertEqual(h, 1 + 3*z + 4*z**2)
        self.assertEqual(h.subs(z, 1), 8)
