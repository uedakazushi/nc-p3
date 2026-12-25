from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from cubic_polar_net import (B, net, alternating, injection, twisted,
                             derivative_check, example)


class CubicPolarNet(unittest.TestCase):
    def test_kernel(self):
        m = alternating(net())
        self.assertEqual(m+m.T, sp.zeros(12))
        self.assertEqual(m.rank(), 10)
        for x in ((1, 0), (0, 1)):
            self.assertEqual(m*injection(*x).T.reshape(12, 1), sp.zeros(12, 1))

    def test_twisted(self):
        s, t = B
        self.assertEqual(twisted(), [-t**3, s*t**2, -s**2*t, s**3])
        self.assertEqual(injection(s, t).T*sp.Matrix(twisted()), sp.zeros(3, 1))

    def test_integration(self):
        self.assertEqual(derivative_check(), [0, 0, 0])

    def test_smooth(self):
        self.assertEqual(example(), (10, True, True, True))
