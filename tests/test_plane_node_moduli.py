from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_moduli import orbits, rational


class PlaneNodeModuli(unittest.TestCase):
    def test_quotient(self):
        u, w, a, b, t = sp.symbols("u w a b t")
        old = rational(u, w, a, b, t)
        new = rational(u/w, 1/w, b/t**2, a/t**2, 1/t)
        self.assertEqual([sp.cancel(x-s*y) for x, y, s in zip(old, new, (1, 1, -1, -1, -1))],
                         [0]*5)
        self.assertEqual(sp.cancel((1+old[2])/(1-old[2])), w)
        self.assertEqual(sp.cancel(t*(old[1]+old[4])/2), a)

    def test_orbits(self):
        m, n, sizes = orbits()
        self.assertEqual((m, n), (80, 96))
        self.assertEqual(sizes, [m*d for d in (12, 12, 12, 24, 36)])
        self.assertEqual(sizes, [n*d for d in (10, 10, 10, 20, 30)])


if __name__ == "__main__":
    unittest.main()
