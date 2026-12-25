"""Check the half-sum divisor and intersections on all 72 marked models."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_reye import add, curve, divs, edges, intersection, plane_groups


class ReyeTest(unittest.TestCase):
    def test_half_sum(self):
        for g in plane_groups().values():
            d, h, s, a = divs(g)
            self.assertEqual(2*a[0], 2*h[0]+sum(u for u, _ in s))
            self.assertEqual(add(a[1], a[1]), add(h[1], h[1], *(v for _, v in s)))

    def test_triples(self):
        for g in plane_groups().values():
            d, h, s, a = divs(g)
            self.assertEqual([intersection(d, *((h,)*(3-i)+(a,)*i))
                              for i in range(4)], [6, 10, 10, -18])
            self.assertEqual([intersection(d, x, h, a) for x in s], [0]*8)

    def test_nodes(self):
        for g in plane_groups().values():
            d, h, s, a = divs(g)
            for ij, e in edges(g).items():
                self.assertEqual(curve(d, s, ij, e, a), -1)
                self.assertEqual(curve(d, s, ij, e, h), 0)
                self.assertEqual([curve(d, s, ij, e, t) for t in s],
                                 [-int(i in ij) for i in range(8)])


if __name__ == '__main__':
    unittest.main()
