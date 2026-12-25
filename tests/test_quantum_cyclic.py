"""Face relabellings, incidence with the intermediate conics, and the trace square."""
from itertools import combinations
from math import prod
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from quantum_cyclic import X, Y, W, check, curve, trace_discriminant, faces, recover


class CyclicTest(unittest.TestCase):
    def test_relabelling(self):
        self.assertEqual(check(), 24)
        self.assertEqual(faces(recover([1, 1, 1, 1])), (1, 1, 1, 1))

    def test_negative(self):
        b = sp.Symbol('b', nonzero=True)
        for d, same in [(1/b, True), (-1/b, False)]:
            f = (X-b*Y)*(X-d*Y)
            self.assertEqual(curve([b, b, d, d]), ((W*W-f)*(W*W+f)).expand())
            self.assertEqual(f.subs({X: 0, Y: 1}) == 1, same)
            self.assertEqual(f.subs({X: 1, Y: 0}), 1)

    def test_orientation(self):
        for z in [[2, 3, 5, sp.Rational(1, 30)], [1, 1, 2, sp.S.Half], [sp.I]*4]:
            self.assertEqual(trace_discriminant(z), prod((x-y)**2 for x, y in combinations(z, 2)))
            for x, y in [(0, 1), (1, 0)]:
                self.assertEqual(curve(z).subs({W: 1, X: x, Y: y}), 0)
