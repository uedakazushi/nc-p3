"""Check the fixed sets and simple transitivity for every nonzero class."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_abel import V, check, coset, fixed, torsor


class AbelTest(unittest.TestCase):
    def test_pairs(self):
        self.assertEqual(check(), 1008)

    def test_fixed(self):
        self.assertEqual(fixed(8, 1), ([9], [1]))

    def test_translations(self):
        for s in V[1:]:
            h, m = torsor(s)
            self.assertEqual((len(h), len(m), h & m), (16, 16, set()))
            for x in m:
                self.assertEqual({coset(s, x ^ t) for t in h}, m)
