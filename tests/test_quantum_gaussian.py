"""The polarization, elliptic pairs, transversality counts and action of i."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from quantum_gaussian import PAIRS, BASE, POINTS, I, H, apply, incidence, nodes


class GaussianTest(unittest.TestCase):
    def test_form(self):
        self.assertEqual(H.det().expand(), 2)
        self.assertEqual({p for p in POINTS if apply(H, p) == (0, 0)}, BASE)
        for m in PAIRS:
            self.assertEqual((m.H*m-H).expand(), sp.zeros(2))
            self.assertEqual((m.det()*m.det().conjugate()).expand(), 2)

    def test_incidence(self):
        for u, v in incidence():
            self.assertEqual((len(u & BASE), len(v & BASE)), (2, 2))
            self.assertEqual((u | v) & BASE, BASE)
            self.assertEqual(len(u & v), 2)
        self.assertEqual(set.union(*nodes()), set(POINTS)-BASE)

    def test_fixed(self):
        scalar = I*sp.eye(2)
        self.assertEqual({p for p in POINTS if apply(scalar, p) == p}, BASE)
        for n in nodes():
            self.assertEqual({apply(scalar, p) for p in n}, n)
