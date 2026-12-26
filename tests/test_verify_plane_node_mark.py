import unittest
from fractions import Fraction
from computations.verify_plane_node_mark import check, data, klein


class MarkLine(unittest.TestCase):
    def test_incidence(self):
        self.assertEqual(check(), ((108, 54), (108, 54), 256))

    def test_transformations(self):
        for a in (Fraction(3), Fraction(1, 3)):
            z, (s, f, _, _) = data(a, Fraction(5))
            for i, r in enumerate(z):
                self.assertEqual((s*r+f)/(r-s), z[(i+2) % 4])
                t = z[(i+1) % 4]
                for x, y, u, v in klein(r, t):
                    self.assertEqual(x+v, 0)
                    self.assertNotEqual(x*v, y*u)
                    if not v:
                        self.assertEqual(y/(u*r), t)
                    else:
                        self.assertEqual({x/u, y/v}, {r, t})
