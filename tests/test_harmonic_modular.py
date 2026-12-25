import sys
from pathlib import Path
import unittest
from math import gcd

from sympy import totient

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from harmonic_modular import LOOPS, action, components, invariants


class Modular(unittest.TestCase):
    def test_orbits(self):
        for n in range(3, 49):
            k, degree, cusps, genus = invariants(n)
            curves = list(components(n))
            self.assertEqual(len(curves), k)
            labels = set()
            for points, cycles in curves:
                self.assertEqual(len(points), degree)
                marks = {(a % gcd(n, 2), b % gcd(n, 2)) for a, b in points}
                self.assertEqual(len(marks), 1)
                labels.update(marks)
                self.assertEqual(sum(c.total() for c in cycles), cusps)
                ram = sum((e-1)*r for c in cycles for e, r in c.items())
                self.assertEqual(2*genus-2, ram-2*degree)
                for v in points:
                    w = v
                    for m in reversed(LOOPS):
                        w = action(n, m, w)
                    self.assertEqual(w, v)
            self.assertEqual(len(labels), k)

    def test_tangent(self):
        for n in range(3, 35):
            total = 0
            for points, _ in components(n):
                tangent = {v for v in points if v[1] == 0}
                total += len(tangent)
                for v in tangent:
                    self.assertEqual(action(n, LOOPS[0], v), v)
                if tangent and n % 2 == 0:
                    self.assertTrue(all((a % 2, b % 2) == (1, 0)
                                        for a, b in points))
            self.assertEqual(total, totient(n)//2)

    def test_small_genera(self):
        self.assertEqual([invariants(n)[-1] for n in range(3, 13)],
                         [0, 0, 1, 0, 4, 0, 7, 1, 16, 1])


if __name__ == "__main__":
    unittest.main()
