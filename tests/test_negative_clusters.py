"""Boundary of the two conics, including nonreduced isolated points."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from negative_clusters import cluster, limits, quotient, recover


class ClusterTests(unittest.TestCase):
    def test_tangents(self):
        self.assertEqual(cluster(0,0),(-1,0,"0,0"))
        self.assertEqual(cluster(F(1,8),2),(None,-32,"0,inf"))
        self.assertEqual(cluster(F(-1,8),2),(0,-32,"inf,0"))
        self.assertEqual(recover(None,4),(F(1,8),F(-1,4)))
        self.assertNotEqual(quotient(-1,0),quotient(2,0))

    def test_reduced(self):
        # (r,s)=(1,3) and (-1,-3)
        self.assertEqual(recover(3,3),(F(1,4),F(-3,16)))
        self.assertEqual(quotient(3,3),(F(4,9),F(5,3),2))
        self.assertEqual(quotient(F(1,3),3),quotient(3,3))

    def test_infinity(self):
        self.assertEqual(limits(3,ribbon=True),{(8,None),(7,3)})
        self.assertEqual(len(limits(3,ribbon=False)),4)
        self.assertEqual(len(limits(0,ribbon=False)),3)
        self.assertEqual(limits(-3,ribbon=False),limits(3,ribbon=False))

    def test_exclusions(self):
        for k,l in [(1,2),(0,0),(None,0),(2,2),(0.5,1)]:
            with self.assertRaises(ValueError):
                recover(k,l)
        for v in [-1,1]:
            with self.assertRaises(ValueError):
                limits(v,ribbon=False)
