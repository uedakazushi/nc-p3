"""The six exceptional components and the two-square-root model."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from quantum_kummer import branch, fibres, separate, add


class KummerTest(unittest.TestCase):
    def test_fibres(self):
        f = fibres()
        self.assertEqual(len(f), 16)
        self.assertEqual({len(v) for v in f.values()}, {4})
        for (s, t), v in f.items():
            for p, q in v:
                self.assertEqual(add(s, t), add(p, p))
                self.assertEqual(add(p, p), add(q, q))

    def test_exceptional(self):
        b = branch()
        self.assertEqual(len(b), 6)
        for key, v in fibres().items():
            for p, q in v:
                self.assertEqual(separate(p, q), key in b)

    def test_addition(self):
        # The x-coordinates of the sum and difference on a short Weierstrass model.
        a, b, u, v = sp.symbols('a b u v')
        x = ((u-v)/(a-b))**2-a-b
        z = ((u+v)/(a-b))**2-a-b
        self.assertEqual(sp.cancel((x-z)*(a-b)**2), -4*u*v)
