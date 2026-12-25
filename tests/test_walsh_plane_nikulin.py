"""Invariants detecting when a dihedral correspondence is induced by a map."""

from collections import Counter
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_nikulin as nik


class NikulinTests(unittest.TestCase):
    def test_radical(self):
        for d in range(1, 255):
            self.assertEqual((len(nik.radical(d)), len(nik.even_part(d))), (128, 64))
        # Splitting into the line and the eight-set discriminant.
        for x in nik.radical(254):
            self.assertEqual(nik.form_twice(x), nik.target_form(x))
        self.assertEqual(Counter(nik.form_twice(x) for x in nik.even_part(254)),
                         Counter({0: 36, 2: 28}))
        self.assertEqual(Counter(nik.form_twice(x) for x in nik.even_part(2)),
                         Counter({0: 28, 2: 36}))

    def test_gluing_length(self):
        for h, order, killed in nik.quotient_types():
            self.assertEqual((order, killed), (16*h, 2**5))

    def test_two_series(self):
        self.assertEqual([t for t in range(2, 8) if nik.even_eight(t)], [2, 4, 5, 7])
        for t in range(1, 80):
            self.assertFalse(nik.square_roots(4*t-1))
        for deg in range(3, 100, 2):
            t = (deg**2+7)//8
            self.assertIn(deg % (4*t-3), nik.square_roots(4*t-3))

    def test_nikulin_index(self):
        self.assertEqual(min(nik.determinant_ratio(13, s) for s in range(7)), 2)
        self.assertEqual(2**(13-6), 128)
