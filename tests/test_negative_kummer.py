"""Numerical invariants of the marked analytic model."""
from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from negative_kummer import (elliptic_j, fiber_profile, marking, pencil_point,
                             resonant, slice_point)


class KummerTests(unittest.TestCase):
    def test_roundtrip(self):
        for p in [(0,0,5,-1),(0,3,2,1),(7,7,3,5),(1,2,17,-3)]:
            self.assertEqual(marking(*slice_point(*p)),p)
        self.assertEqual(elliptic_j(0),1728)

    def test_partitions(self):
        first = pencil_point(7,(1,2,3,6))
        self.assertEqual(first,pencil_point(7,(-6,-3,-2,-1)))
        transpose = pencil_point(7,(1,3,2,6))
        self.assertNotEqual(first,transpose)
        B,R,L,M = marking(*first)
        self.assertEqual(marking(*transpose),(R,B,L,M))

    def test_fibers(self):
        self.assertEqual(fiber_profile(7,9),(0,4,2,(2,)))
        self.assertEqual(fiber_profile(3,3),(1,2,1,(4,)))
        self.assertEqual(fiber_profile(0,0),(2,0,0,(2,4)))
        self.assertEqual(resonant(1,(0,0,3),(0,2,0)),(False,False,2))
        self.assertEqual(resonant(1,(0,0,3),(1,0,1)),(False,False,1))

    def test_exclusions(self):
        for data in [(1,(1,2,3,4)), (3,(6,12,2,4)), (3,(8,2,16,4)), (1,(0,0,0,0))]:
            with self.assertRaises(ValueError):
                marking(*data)
        with self.assertRaises(ValueError):
            resonant(1,(1,0,0),(1,1,0))
        with self.assertRaises(ValueError):
            slice_point(4,1,1,2)
        with self.assertRaises(ValueError):
            elliptic_j(sp.Float("0.123"))
