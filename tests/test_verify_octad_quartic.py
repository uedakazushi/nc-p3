import unittest

import sympy as sp

from computations.verify_octad_quartic import allocate, check_table, pencil


class OctadQuarticTest(unittest.TestCase):
    def test_branch_and_characteristic_polynomial(self):
        poly = sp.Poly(pencil(), sp.Symbol("t"))
        self.assertEqual(poly.degree(), 5)
        self.assertTrue(poly.is_monic)

    def test_multiplicities(self):
        self.assertEqual(check_table(4), 182)
        self.assertEqual(check_table(5), 405)

    def test_sign_for_order_four(self):
        self.assertTrue(allocate(5, 4, (5, 0), ()))
        self.assertTrue(allocate(5, 4, (0, 5), ()))
        self.assertFalse(allocate(5, 3, (5, 0), ()))
        self.assertFalse(allocate(4, 2, (0, 4), ()))
