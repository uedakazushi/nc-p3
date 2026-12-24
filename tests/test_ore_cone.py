"""Cases on the two sides of the Ore resonance."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from ore_cone import cone_profile, ribbon_relations


class OreConeTests(unittest.TestCase):
    def test_elliptic(self):
        c = cone_profile(3,2,(2,-3,1))
        self.assertEqual((c.w,c.j), (sp.Rational(9,2),1728))
        several = [cone_profile(sp.Rational(1,3),2,(1,-3,2)),
                   cone_profile(3,sp.Rational(1,2),(6,-18,12))]
        self.assertTrue(all(s.w==c.w and s.j==c.j and s.other_components==()
                            for s in several))
        self.assertIsNone(cone_profile(3,2,(1,2,1)).j)
        self.assertIsNone(cone_profile(1,2,(1,0,1)).j)

    def test_wall(self):
        self.assertEqual(cone_profile(-1,1,(1,0,0)).other_components,("P","B","N"))
        self.assertEqual(cone_profile(-1,1,(0,1,0)).other_components,("P","B"))
        self.assertEqual(cone_profile(sp.I,-1,(1,2,3)).other_components,("P","C-","W"))
        self.assertEqual(cone_profile(-1,-1,(1,1,0)).other_components,("C-",))
        self.assertEqual(cone_profile(2,4,(1,1,0)).other_components,("P",))

    def test_jet(self):
        for a,b in [(1,-1),(0,1),(1,1),(2,3)]:
            h,x,y = ribbon_relations(a,b)
            self.assertEqual((x-h,y-h),(a,b))
            self.assertEqual(ribbon_relations(b,a),(h,y,x))

    def test_bad_data(self):
        for k,l,f in [(0,1,(1,0,1)), (1,1,(1,0,1)), (2,2,(0,0,0)),
                      (2,2,(1,0.1,3))]:
            with self.assertRaises(ValueError):
                cone_profile(k,l,f)
        with self.assertRaises(ValueError):
            ribbon_relations(0,0)
