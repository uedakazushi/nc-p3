"""Numerical consequences of the two depth conditions. No depth oracle is used."""
from importlib.util import find_spec
from math import comb
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
if find_spec('flint'):
    from verify_folded_depth import hilbert


class FoldedDepthTests(unittest.TestCase):
    @unittest.skipUnless(find_spec('flint'), 'requires python-flint')
    def test_euler(self):
        hilbert()

    def test_single_monomial(self):
        # Synthetic Hilbert functions, with no assumption of realizability.
        a = 7
        for offset in [None, a]:
            h = [comb(n+3, 3)+(comb(n-offset+3, 3) if offset and n >= offset else 0)
                 for n in range(24)]
            euler = [sum((-1)**j*comb(4, j)*h[n-j] for j in range(min(n, 4)+1))
                     for n in range(len(h))]
            self.assertEqual([i for i, x in enumerate(euler) if x],
                             [0, a] if offset else [0])
            self.assertEqual(sum(euler), 2 if offset else 1)

    def test_equality_and_torsion(self):
        # Over P of weights (4,8), adjoining k(-7) costs a generator but no rank.
        z = sp.Symbol('z')
        f = (1-z**4)*(1-z**8)
        for extra in [0, 1]:
            m = (1+z**7)/f + extra*z**7
            self.assertEqual(sp.cancel(m*f).subs(z, 1), 2)
            self.assertEqual(sp.expand((1+(1+extra)*z**7)-sp.cancel(m*f)),
                             extra*(z**11+z**15-z**19))


if __name__ == '__main__':
    unittest.main()
