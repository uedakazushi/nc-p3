"""Checks for the genus two pencil, its decorations and the two integral lattices."""

import sys
import unittest
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from negative_enriques import marks, parity_code, pencil, reduction, residues, roots


class EnriquesTests(unittest.TestCase):
    def test_pencil(self):
        self.assertEqual(pencil(), [(8, 0), (4, 2), (0, 4)])

    def test_decorations(self):
        self.assertEqual([marks(i) for i in range(3)], [{2: 45}, {4: 6}, {6: 1}])

    def test_nine_pairs(self):
        codes = parity_code()
        self.assertEqual(len(codes), 2048)
        pairs = sorted(roots(codes, h, k) for h, k in product(range(1, 4), repeat=2))
        self.assertEqual(pairs, [(t, 112) for t in (2, 4, 6, 8, 10, 16, 20, 24, 30)])

    def test_residues(self):
        self.assertEqual(residues(), {(0, 0): 8, (0, 1): 8, (4, 0): 48,
                                      (4, 1): 48, (8, 0): 16})

    def test_ten(self):
        self.assertEqual(reduction(), 10)


if __name__ == '__main__':
    unittest.main()
