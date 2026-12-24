"""Small configurations at the collisions, period locus and conductor."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from negative_five_points import configuration, from_cluster, from_node, from_tacnode


class FivePointsTests(unittest.TestCase):
    def test_curve_and_isogeny_data(self):
        z = from_node(2,3,5)
        self.assertEqual(z, (F(-9,16),F(33,32),F(225,896)))
        self.assertEqual(z.cover(),"smooth")
        self.assertEqual(z.classification().period,2)
        self.assertEqual(configuration(-2,-2,1).cover(),"two elliptic curves")
        self.assertEqual(configuration(0,0,1).cover(),"four branches")

    def test_duality(self):
        z = from_tacnode(0,2)
        self.assertEqual(z.classification(),(True,False,1,False,False))
        self.assertEqual(z.exchange().classification(),(False,True,1,False,False))
        self.assertEqual(z.cover(),"one node")
        self.assertEqual(configuration(1,0,2).cover(),"two nodes")

    def test_intersections(self):
        a = configuration(F(1,2),F(1,2),1)
        self.assertEqual(a.classification(),(False,False,1,True,True))
        self.assertEqual(a.divisor(),(-1,0))
        self.assertTrue(configuration(F(1,2),3,2).classification().walsh)
        self.assertFalse(configuration(F(1,2),3,2).classification().reflection)

    def test_conductor(self):
        for u in [0,5]:
            x,y = [configuration(2,b,u) for b in [-1,2]]
            self.assertEqual(x.closed_point()==y.closed_point(),u==0)
        with self.assertRaises(ValueError):
            configuration(2,4,0).classification()

    def test_exclusions(self):
        for args in [(2,1,1),(1,2,0),(0,1,2)]:
            with self.assertRaises(ValueError):
                from_node(*args)
        for args in [(1,2,3),(0,1,1),(0.1,3,0)]:
            with self.assertRaises(ValueError):
                from_cluster(*args)
