import sys
import unittest
from pathlib import Path
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_polar_k3 as p


class PolarSurface(unittest.TestCase):
    def test_middle(self):
        for f in (p.F, p.SPECIAL):
            self.assertEqual(p.catalecticant(f).rank(), 5)
            self.assertEqual(p.catalecticant(f)*sp.Matrix([0, 0, 1, -1, 0, 0]), sp.zeros(6, 1))

    def test_identities(self):
        self.assertEqual(p.derivatives(sp.symbols('f:9')), (0, 0))

    def test_two_projections(self):
        for f in (p.F, p.SPECIAL):
            self.assertTrue(p.smooth(p.determinant(f), p.Q))
        self.assertTrue(p.smooth(p.clebsch(p.F), p.Q))
        self.assertFalse(p.smooth(p.clebsch(p.SPECIAL), p.Q))
        q = (0, 1, 0)
        self.assertEqual(p.surface(p.SPECIAL).subs(dict(zip(p.Q, q))), 0)
        self.assertIsNone(p.coincidence(p.F, q))
        self.assertNotEqual(p.coincidence(p.SPECIAL, q).det(), 0)


if __name__ == '__main__':
    unittest.main()
