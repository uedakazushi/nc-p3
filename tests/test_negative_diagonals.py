"""Divisors on opposite lines and modular coordinates of nodal limits."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from negative_diagonals import (LINE, LEFT_DOUBLE, HARMONIC, INTERIOR, ENDS,
                                classes, coordinate, incidence, nodal_markings)


class DiagonalTests(unittest.TestCase):
    def test_monodromy(self):
        value = coordinate(2,3)
        self.assertEqual(coordinate(2,sp.Rational(2,3)),value)
        self.assertEqual(coordinate(2,-3),value)
        self.assertEqual(coordinate(sp.Rational(1,2),sp.Rational(1,3)),value)
        self.assertEqual(coordinate(-1,sp.I),(0,4))
        self.assertEqual(coordinate(-1,1),(0,0))

    def test_incidence(self):
        self.assertEqual(incidence(-1,1,(LINE,LINE)),set("WLPQ"))
        self.assertEqual(incidence(-1,1,(LINE,INTERIOR)),set("WPQ"))
        self.assertEqual(incidence(-1,1,(LEFT_DOUBLE,HARMONIC)),set("W"))
        self.assertEqual(incidence(2,0,(LEFT_DOUBLE,LEFT_DOUBLE)),set())
        self.assertEqual(sum(t.dimension for t in classes(-1,1)),2)
        self.assertEqual(sum(t.integral_nodal for t in classes(2,1)),4)

    def test_slopes(self):
        self.assertEqual(nodal_markings(sp.I,2,2),((0,4),(0,4)))
        self.assertEqual(nodal_markings(2,1,None),((sp.Rational(5,2),sp.Rational(8,9)),None))
        self.assertEqual(nodal_markings(2,1,-1),nodal_markings(-sp.Rational(1,2),-1,1)[::-1])
        self.assertEqual(nodal_markings(2,None,None),(None,None))

    def test_exclusions(self):
        for p in [0,1,sp.Float("1.5")]:
            with self.assertRaises(ValueError):
                classes(p,1)
        for t in [(2,1,(ENDS,ENDS)), (2,3,(LINE,INTERIOR))]:
            with self.assertRaises(ValueError):
                incidence(*t)
        with self.assertRaises(ValueError):
            nodal_markings(-1,0,2)
