"""Incidence enumeration for a nodal quartic."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from nodal_geiser import (admissible, deck, dot, enumeration, fixed_lines, h, ROOTS)


class NodalGeiserTests(unittest.TestCase):
    def test_table(self):
        self.assertEqual({k:p[1] for k,p in enumeration().items()},
                         {(0,0):288,(1,0):80,(2,0):24,(3,0):8,(3,1):12,
                          (4,0):4,(4,1):4,(5,2):2,(6,4):1})

    def test_concurrence(self):
        def root(s):
            return (1,)+tuple(-int(str(i) in s) for i in range(7))
        for ss,n in [(("012","034","056"),1),(("012","034","135"),0)]:
            roots = [root(s) for s in ss]
            self.assertTrue(all(g in ROOTS for g in roots))
            self.assertEqual(len(fixed_lines(roots)),n)
            self.assertEqual(dot(deck(h,roots),h),5)
            self.assertEqual(deck(deck(h,roots),roots),h)
            self.assertEqual(len(admissible(roots)),[16,24][n])

    def test_signs(self):
        x = ROOTS[0]
        self.assertEqual(len(admissible([x])),len(admissible([tuple(-i for i in x)])))
        self.assertEqual(len(admissible([x])),160)
