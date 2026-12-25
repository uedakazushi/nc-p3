import sys
from pathlib import Path
import unittest
from sympy import Poly, Rational

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from harmonic_polygons import (
    hexagons, intersection, l, primitive, sixth, triangles, triple, twice,
)


class Polygons(unittest.TestCase):
    def test_special(self):
        self.assertEqual(twice().subs(l, 1), -Rational(1, 3))
        self.assertEqual(triple(twice()).diff(l).subs(l, 1), -Rational(64, 27))

    def test_hexagons(self):
        self.assertEqual(triple(-3), -triangles)
        self.assertEqual((sixth()-hexagons*triangles).expand(), 0)
        p = Poly(sixth(), l)
        self.assertTrue(p.is_sqf)
        self.assertTrue(p.eval(0) and p.eval(-3))
        self.assertEqual(Poly(hexagons, l).degree(), primitive(6))

    def test_orders(self):
        counts = {n: primitive(n) for n in range(3, 49)}
        for n in range(1, 49):
            total = sum(m for d, m in counts.items() if n % d == 0)
            self.assertEqual(intersection(n), 2*total+int(n % 2 == 0))
            self.assertEqual(total, (n*n-1)//4)


if __name__ == "__main__":
    unittest.main()
