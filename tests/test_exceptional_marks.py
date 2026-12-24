"""The two six-sheeted covers, Prym, Fricke, and marked period one."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from exceptional_marks import counts, excluded, h, period_one, prym, segre, t, w, x


class MarkTests(unittest.TestCase):
    def test_orbits(self):
        self.assertEqual(counts(), ([1, 3, 6], (3, 6, 6)))

    def test_segre(self):
        disc = 46656*(h-322)**2*(h-2)**3*(h+2)*(h*h+72*h+108)**2
        self.assertEqual(sp.expand(segre()-disc), 0)

    def test_excluded(self):
        g, values = excluded()
        self.assertEqual(g, 27*w**6+54*w**5-369*w**4+504*w**3-300*w*w+96*w-16)
        self.assertEqual(sp.Poly(values, x, modulus=7).all_coeffs(), [1, 0, 2, 2, -3, -1, 2])
        self.assertEqual(sp.gcd(values, values.diff(x)), 1)

    def test_two_involutions(self):
        m = prym()
        self.assertEqual(m, sp.Matrix([[0, 1], [16, 0]])*sp.Matrix([[4, 1], [128, -4]])/4)
        self.assertEqual(m.charpoly().all_coeffs(), [1, -36, 144])

    def test_period_one(self):
        self.assertEqual(sp.cancel(period_one()*t**4*(t+1)**2/(48*(t-1)**2)
                                   -(t*t-4)*(t*t-3)), 0)


if __name__ == '__main__':
    unittest.main()
