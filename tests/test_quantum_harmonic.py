"""Compare the period with the twists and count boundary orbits."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from quantum_harmonic import harmonic, extensions, counts, boundary, intersection


class HarmonicTest(unittest.TestCase):
    def test_period(self):
        self.assertEqual(harmonic(), sp.diag(8, 2))
        self.assertEqual(harmonic().det(), 16)

    def test_overlattice(self):
        self.assertEqual(extensions(), [(1, 1)])
        g = sp.Matrix([[1, 1], [-1, 1]])/2
        self.assertEqual(g.T*sp.diag(4, 4)*g, sp.diag(2, 2))

    def test_orbits(self):
        p = boundary((0, 2, 1, 3), True)
        self.assertEqual(counts(p), (13, 6))
        self.assertEqual(intersection()[p, p], intersection())
        self.assertEqual([p[i] for i in p], list(range(20)))
