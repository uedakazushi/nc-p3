"""Geometric invariants on the stable genus-two image of the exceptional family."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from exceptional_moduli import (exceptional_pair, branch_sextic, stable_j,
                                b, c, invariants, elliptic_cubic, s)


class ExceptionalModuliTests(unittest.TestCase):
    def test_generic(self):
        j, genus, f = exceptional_pair(2, 1)
        self.assertEqual((j, genus), (3456, 2))
        self.assertEqual(stable_j(f), j)
        h = f.subs({b:2*b+3*c,c:5*b+7*c}, simultaneous=True)
        self.assertEqual(stable_j(-11*h), j)
        self.assertEqual(exceptional_pair(-16, 4)[0], j)

    def test_boundary(self):
        for A,B,j0,g in [(0,1,1728,1), (3,0,0,1), (8,2,sp.oo,0)]:
            j, genus, f = exceptional_pair(A,B)
            self.assertEqual((j,genus), (j0,g))
            self.assertEqual(stable_j(f), j0)
            self.assertEqual(stable_j(f.subs({b:b+c,c:b-c}, simultaneous=True)), j0)

    def test_critical_ratio(self):
        f = branch_sextic(1, 0)
        I,J,R = invariants(f)
        self.assertEqual((I,J),(0,0))
        self.assertNotEqual(R,0)
        self.assertEqual(sp.factor(elliptic_cubic(8,2)), (s-4)*(s+2)**2)

    def test_invalid(self):
        for pair in [(0,0), (1.0,0)]:
            with self.assertRaises(ValueError):
                exceptional_pair(*pair)
        for f in (b**5+c**5, b**3*(b+c)*(b+2*c)*(b+3*c), b**2*c**2*(b-c)**2,
                  branch_sextic(8,2)):
            with self.assertRaises(ValueError):
                stable_j(f)
