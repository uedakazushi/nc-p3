import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from sympy import prod

from log_proper import (
    branch, central, chart, e, exceptional, factor, p, q, recover, squares,
    stabilizer, u, z,
)


class ProperQuotient(unittest.TestCase):
    def test_sections(self):
        a, b, c, d = chart()
        self.assertEqual((a+b+c+d).expand(), 0)
        self.assertEqual(recover(chart()), (e, u, z))
        self.assertEqual(recover((-b, -a, -c, -d)), (e, -u, z))
        self.assertEqual(recover((-a, -b, -d, -c)), (-e, u*z, 1/z))

    def test_signs(self):
        self.assertEqual({v for _, v in stabilizer()}, {(p, q), (-p, q), (p, -q), (-p, -q)})
        self.assertEqual([v.subs({p: 0, q: 0}) for v in squares()], [0, 1, 1])

    def test_distinguished_points(self):
        line, disc, torsion = branch()
        self.assertEqual(factor(line-16*prod(central())), 0)
        self.assertEqual(factor(disc/q**2).subs({p: 0, q: 0}), 4)
        self.assertEqual(factor(torsion/p**2).subs({p: 0, q: 0}), 1)
        self.assertEqual([exceptional(1, t) for t in [1, 0, -1]], [(4, 0), (1, 1), (0, 4)])
        self.assertEqual(factor(line-(p**2-4)*(p**2-q**2)), 0)


if __name__ == "__main__":
    unittest.main()
