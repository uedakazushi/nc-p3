from pathlib import Path
from math import factorial
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_residual as r


class ResidualCover(unittest.TestCase):
    def test_curve(self):
        w, z = r.residual()
        self.assertEqual((w.degree(), z.degree(), w.gcd(z).degree()), (8, 24, 0))
        self.assertEqual(z.gcd(z.diff()).degree(), 0)
        self.assertEqual([(a.degree(), b) for a, b in r.reduction(71).factor()[1]], [(24, 1)])

    def test_group(self):
        for n in (3, 4, 8):
            self.assertEqual(r.local_group(n).order(), 6**n*factorial(n)//2)

    def test_splitting(self):
        self.assertEqual(r.splitting(), (22, True))


if __name__ == '__main__':
    unittest.main()
