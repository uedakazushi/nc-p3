"""Checks independent of the normal-form argument in the manuscript."""
import unittest

from computations.verify_septic_hexagon import conic_kernel, deformation, forbidden, minors


class TestContractedPlane(unittest.TestCase):
    def test_minors(self):
        self.assertEqual(tuple(minors()), forbidden)
        self.assertEqual(len(forbidden), 9)

    def test_local_deformations(self):
        self.assertEqual([deformation(i) for i in range(4)], [0, 6, 6, 6])

    def test_conic_constraint(self):
        self.assertEqual(conic_kernel([-7, -4, 0, 2, 5, 12, 20], 0, 6), 5)
