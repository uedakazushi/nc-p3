"""Two elliptic curves and the harmonic points of the stable polygon locus."""
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from negative_polygons import polygon, ratio_chart, square_at_point


class PolygonTests(unittest.TestCase):
    def test_digon(self):
        p = polygon(-4,2,8)
        self.assertEqual(p, (F(25,16),F(1,4),1,F(-1,2),F(-1,2),1,0))
        self.assertEqual(p,ratio_chart(p.alpha2,p.ratio,p.product))
        self.assertEqual(p,polygon(-4,-2,-8))
        self.assertEqual(square_at_point(p.ratio,p.product),0)
        self.assertEqual(ratio_chart(p.alpha2,p.ratio,1/p.product).period,2)

    def test_degenerations(self):
        self.assertEqual(polygon(1,0,4)[-2:],(1,2))
        self.assertEqual(polygon(1,1,1)[-2:],(1,2))
        self.assertEqual(polygon(-4,-5,-4)[-2:],(2,2))
        self.assertEqual(polygon(2,None,2)[-2:],(1,1))

    def test_infinite(self):
        self.assertEqual(polygon(2,2,0),polygon(2,2,None))
        self.assertIsNone(polygon(2,2,0).b2)
        self.assertIsNone(polygon(2,None,2).ratio)

    def test_exclusions(self):
        for args in [(-1,3,4),(0,1,1),(2,None,None),(2,-1,2),(1,0,1)]:
            with self.assertRaises(ValueError):
                polygon(*args)
        for args in [(1,2,3),(0,1,1),(2,1,1),(2,-1,1),(2,3,0)]:
            with self.assertRaises(ValueError):
                ratio_chart(*args)
        with self.assertRaises(ValueError):
            square_at_point(0,2)
