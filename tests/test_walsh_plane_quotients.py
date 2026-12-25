"""Check the two constructions at a=85 and their odd discriminant labels."""

from itertools import combinations
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_quotients as quot


class QuotientsTests(unittest.TestCase):
    def test_orthogonal_basis(self):
        for i, row in enumerate(quot.gram()):
            self.assertEqual(row[i], 170 if i == 0 else -2)
            self.assertTrue(all(a == 0 for j, a in enumerate(row) if i != j))
        self.assertEqual([sum(c) % 2 for c in zip(*quot.CHANGE[1:])], [0, 1, 1, 1])

    def test_nef_reduction(self):
        u, *coeff = quot.CHANGE[0]
        self.assertTrue(all(c >= 0 and c % (2*quot.A) == 0 for c in coeff))
        self.assertTrue(0 < u < 2*quot.A)
        self.assertEqual(quot.degrees(), [303, 593, 883])

    def test_residues(self):
        self.assertEqual(quot.representatives(), [13, 38])
        self.assertEqual(quot.CHANGE[0][0]*quot.DEG % quot.A, (-38) % quot.A)
        self.assertEqual(2*quot.A, quot.DEG**2+1)

    def test_stars(self):
        stars = quot.stars()
        self.assertEqual(len(stars), 8)
        self.assertTrue(all(len(s) == 7 for s in stars))
        self.assertTrue(all(len(s & t) == 1 for s, t in combinations(stars, 2)))
        self.assertEqual(set.union(*(set(s) for s in stars)), set(quot.edges()))
