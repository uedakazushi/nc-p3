from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from cubic_luroth_k3 import B, Q, surface, certificate, charts


class CubicLurothK3(unittest.TestCase):
    def test_bidegree(self):
        powers = sp.Poly(surface(), *(B+Q)).monoms()
        self.assertEqual({(sum(m[:2]), sum(m[2:])) for m in powers}, {(2, 3)})

    def test_discriminant(self):
        self.assertEqual(certificate(), (24, 0, 20))

    def test_smooth(self):
        self.assertTrue(charts())
