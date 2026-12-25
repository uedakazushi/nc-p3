import unittest

from computations.relative_spin import FACTORS, KOSZUL, bounds, curve_numbers, degree, terms


class SpinCurve(unittest.TestCase):
    def test_koszul(self):
        self.assertEqual(bounds("O"), [2, None, 4])
        self.assertEqual(bounds("O1"), [None, None, 4])
        self.assertEqual(bounds("O2"), [None, 2, 4])
        self.assertEqual(bounds("E"), [0, 2, None])
        self.assertEqual(bounds("E'"), [1, None, None])

    def test_unique_first_term(self):
        self.assertEqual([x for x in terms(FACTORS["E"], KOSZUL[0])
                          if degree(*x) == 0], [(0, 0, 0)])

    def test_degree_and_genus(self):
        self.assertEqual(curve_numbers(), (20, 21))
