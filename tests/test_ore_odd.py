from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from ore_odd import K, ratios, profiles, critical
from ore_iterates import pair, d, u


class OreOdd(unittest.TestCase):
    def test_central_and_negative(self):
        self.assertEqual(profiles(True), (7, [[2, 2, 2, 1], [2, 2, 1, 1, 1],
                                              [2, 1, 1, 1, 1, 1]]))
        self.assertEqual(profiles(False), (4, [[4], [2, 2], [2, 2]]))
        for n, r in zip((3, 5), ratios(True)):
            a, b = pair(n)
            self.assertEqual(sp.cancel((a/b).subs({u: K**-2, d: (K-2)/K**2})-r), 0)

    def test_critical(self):
        self.assertEqual(critical(True)[-2:], [sp.Rational(4, 25)+28*sp.I/25, 0])
        self.assertEqual(critical(False)[-2:], [-1, 0])

    def test_walsh(self):
        for central in (True, False):
            r, s = ratios(central)
            self.assertEqual(sp.factor((r-1).as_numer_denom()[0]), K*(K-2))
            self.assertEqual(s.subs(K, 0), 1)
        for a in (-sp.I, -1, sp.I):
            self.assertEqual(sum(a**i for i in range(4)), 0)


if __name__ == "__main__":
    unittest.main()
