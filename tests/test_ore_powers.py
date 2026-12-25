from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from ore_powers import p, jets, minors, survivors


class OrePowers(unittest.TestCase):
    def test_minor_pair(self):
        f, g = minors()
        self.assertEqual(sp.expand(f-1536*(p-1)*(3*p-4)**2), 0)
        self.assertEqual(sp.expand(g+2048*(p-1)*(108*p**3+261*p**2-1659*p+1438)), 0)
        self.assertEqual(sp.Poly(sp.gcd(f, g), p).monic().as_expr(), p-1)

    def test_diagonal(self):
        a = jets().subs(p, 1)
        self.assertEqual(list(a[0, :]), [0, -12, 16, -6])
        self.assertEqual(a[2, 0], 48)
        self.assertEqual(a[:3, :3].det(), 1536)
        self.assertEqual(a*sp.Matrix([1, 2, 3, 4]), sp.zeros(5, 1))

    def test_permutations(self):
        self.assertEqual(survivors(), [(1, 2, 3, 4)])


if __name__ == "__main__":
    unittest.main()
