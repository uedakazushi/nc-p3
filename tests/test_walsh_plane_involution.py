from collections import Counter
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_involution as W


class PlaneInvolution(unittest.TestCase):
    def test_equations(self):
        self.assertEqual([sp.expand(x) for x in W.equations()], [0, 0])
        for p in [2, 3, 5, 7]:
            n, _, rank = W.symplectic(p)
            self.assertEqual((24-n)/p+p*n, 24)
            self.assertGreaterEqual(rank, 8)

    def test_reduction(self):
        for x in range(256):
            self.assertEqual(W.base_q(x, 0, 0), W.pair(x, 255))
        for t in range(64):
            for x in range(64):
                self.assertEqual(W.base_q(x, 255, t), W.base_q(0, 0, t))
                self.assertEqual(W.reduced(t, x), W.base_q(0, 0, t ^ x) ^ W.base_q(0, 0, t))

    def test_arf(self):
        self.assertEqual(Counter(map(W.zeros, range(64))), {28: 28, 36: 36})
        self.assertEqual(W.odd(), [t for t in range(64) if W.base_q(0, 0, t)])

    def test_counts(self):
        for t in W.odd():
            self.assertEqual(W.lift_count(t), {0: 2**13, 1: 2**13})
        self.assertEqual(set(W.sizes().values()), {2**20})
