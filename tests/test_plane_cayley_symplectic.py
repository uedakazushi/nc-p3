"""Check the septad counts over F2 and compare two ways to get a sextuple over Q."""
from functools import reduce
from operator import xor
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_symplectic import incidence, septads, third, normalize


class SymplecticTest(unittest.TestCase):
    def test_counts(self):
        self.assertEqual(incidence(), (288, 1008, {6}))

    def test_relation(self):
        for block in septads():
            self.assertEqual(reduce(xor, block), 0)
            self.assertEqual(len({reduce(xor, (v for i, v in enumerate(block[:6])
                                               if 1 << i & mask), 0)
                                  for mask in range(64)}), 64)

    def test_singular_fibres(self):
        a, b = normalize(2, 3, 5), normalize(11, 31, 89)
        self.assertEqual(third(a, b), (2, 1))
        self.assertEqual(third(b, a), (2, 1))
