import unittest

from computations.square_picard import pencil_kind, polygon, x, y, z, w


class PureSquarePicard(unittest.TestCase):
    def test_polygon(self):
        for degrees in [(1,1,1,1), (1,2,1), (2,2), (1,3), (4,)]:
            pair, edge = polygon(degrees, -1)
            self.assertEqual(pencil_kind(*pair), "multiplicative")
            self.assertEqual(len(edge), 6)

    def test_determinant(self):
        f = x*x+y*y+z*z+w*w
        g = y*y+2*z*z+3*w*w
        self.assertEqual(pencil_kind(f, g), "elliptic")
        self.assertEqual(pencil_kind(2*x*z+y*y, 2*x*y+w*w), "additive")
        self.assertEqual(pencil_kind(x*x, y*y), "additive")

    def test_plane_and_line(self):
        self.assertEqual(pencil_kind(x*y, x*z), "transverse")
        self.assertEqual(pencil_kind(z*(x+y), z*(z-x-y)), "incident")

    def test_exclusions(self):
        for d, t in [((3,),-1), ((4,),0), ((4,),1), ((4,),0.5)]:
            with self.assertRaises(ValueError):
                polygon(d, t)
        for f, g in [(x**2,2*x**2),(x,x*y),(x*y,z*w+1),(x*y,0.1*z*w)]:
            with self.assertRaises(ValueError):
                pencil_kind(f, g)
