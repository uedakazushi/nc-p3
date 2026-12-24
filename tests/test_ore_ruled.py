"""Additive cone quotient and incidence."""
import sys
from pathlib import Path
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from ore_ruled import bracket, coords, incident, linear_directions, quotient, recover


class OreRuledTests(unittest.TestCase):
    def test_generic_roundtrip(self):
        C = sp.Matrix([[1,2],[3,4]])
        q = sp.Matrix([2,5,3])
        for kind in ("22","31"):
            B = bracket(kind,C,q)
            self.assertEqual(recover(kind,B),(C,q))
            N, = linear_directions(B)
            self.assertEqual(N,quotient(kind)[0].jacobian(coords))
            self.assertIsNone(incident(kind,C,q))

    def test_special_section(self):
        C = sp.diag(1,-1)
        for q,ans in [([1,0,0],"Bsing"),([1,0,2],"B4"),([0,1,1],None)]:
            self.assertEqual(incident("31",C,q),ans)
        self.assertEqual(incident("31",[[0,1],[1,0]],[1,0,1]),"B3+1")
        self.assertEqual(incident("22",C,[0,0,1]),"L")

    def test_special_fixed_point(self):
        for diag,ans in [([-5,7],"E12"),([-1,-5],"E23"),([1,-3],"L")]:
            C = sp.diag(*diag)
            self.assertEqual(incident("31",C,[1,2,0]),ans)
            self.assertIsNone(incident("31",C,[1,2,3]))

    def test_invalid(self):
        C = sp.eye(2)
        q = [0,1,0]
        with self.assertRaises(ValueError):
            recover("22",bracket("31",C,q))
        with self.assertRaises(ValueError):
            bracket("31",C,[0,0.5,0])
        with self.assertRaises(ValueError):
            incident("31",sp.zeros(2),q)
