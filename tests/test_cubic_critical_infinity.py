from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from cubic_critical_infinity import table, check, data
from cubic_critical_residue import differential


class CriticalInfinity(unittest.TestCase):
    def test_all_five(self):
        f, b = check()
        self.assertEqual(f, differential()[1].monic())
        self.assertEqual((f.degree(), f.gcd(f.diff()).degree(), f.gcd(b).degree()), (5, 0, 0))

    def test_modular(self):
        self.assertTrue(sp.isprime(991))
        self.assertEqual(table(), ([1, 545, 8, 412, 938, 843],
                                   {103: 121, 241: 683, 312: 266, 848: 975, 924: 108}))

    def test_values(self):
        def scalar(c):
            return int(c.p)*pow(int(c.q), -1, 991) % 991
        self.assertEqual([scalar(v) for v, *_ in data()], [845, 246, 620, 675, 516, 908, 291, 346])
        f, b = check()
        for z, a in table()[1].items():
            self.assertEqual(scalar(f.eval(z)), 0)
            self.assertEqual(scalar(b.eval(z)), a)
