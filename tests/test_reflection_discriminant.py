import unittest

import sympy as sp

from computations.reflection_discriminant import (S, T, cones, cubic_cone, two_cones)


class ReflectionDiscriminant(unittest.TestCase):
    def test_dual_quotients(self):
        t = two_cones(1,2,3,5)
        self.assertEqual(t.parameter,480)
        self.assertEqual(t[1:],two_cones(1,1,1,sp.Rational(1,16*480))[1:])
        self.assertEqual(two_cones(1,1,1,sp.Rational(1,8)).j_intersection,1728)

    def test_same_determinant(self):
        webs = [cubic_cone(3,i) for i in (0,1,3)]
        self.assertEqual(len(set(q.det().expand() for q in webs)),1)
        self.assertEqual(len(set(q[1:,1:].adjugate()[0,0].expand() for q in webs)),3)
        self.assertTrue(all(q.diff(S).rank()==1 for q in webs))

    def test_polygon(self):
        x, z, y, w = T
        self.assertEqual(cones(0,0,0,0).det(),x*z*y*w)
        self.assertEqual(cones(1,0,1,1).det().expand(),
                         ((x*z-y*y)*(y*w-(z+x)**2)).expand())

    def test_excluded_parameters(self):
        for b in (0,sp.Rational(1,16),0.5):
            with self.assertRaises(ValueError):
                two_cones(1,b,1,1)
        with self.assertRaises(ValueError):
            cubic_cone(1,0)
        with self.assertRaises(ValueError):
            cubic_cone(3,2)
