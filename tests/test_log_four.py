"""Inverse maps for the four-plane component."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from log_four import ribbons, complete_quadrilateral, four_form, commutators, four_class, x, y, z, t


class LogFourTests(unittest.TestCase):
    def test_double_lines(self):
        self.assertEqual(ribbons(3, 2, -2), {('I', 3), ('I', sp.Rational(1, 3))})
        self.assertEqual(ribbons(-1, 1, 0), {('J', -1, 2), ('J', -1, -2)})
        self.assertEqual(ribbons(3, 2, 5), ribbons(sp.Rational(1, 3), 10, 4))
        self.assertNotEqual(ribbons(3, 1, 0), ribbons(3, 0, 1))

    def test_cotangent(self):
        self.assertEqual(four_class('22', 15, 3, 5), four_class('22', -1))
        self.assertEqual(four_class('31', -8, 2), four_class('31', -1))
        self.assertNotEqual(four_class('31', 1, 2), four_class('31', -1, 2))
        self.assertNotEqual(four_class('4'), four_class('4p'))

    def test_quadrics(self):
        d = lambda g: sp.Matrix([g.diff(i) for i in (x,y,z,t)])
        for kind, f, g in [('22', x*t, y*t+z*x), ('4p', x**2, x*t-y*z)]:
            self.assertEqual(four_form(kind), (f*d(g)-g*d(f)).applyfunc(sp.expand))
        self.assertEqual(commutators('31', 7)[1,2]-commutators('31')[1,2], -7*x**2)

    def test_complete_quadrilateral(self):
        lines = [(1,0,0),(0,1,0),(0,0,1),(1,1,1)]
        vertices, r = complete_quadrilateral(lines, (2,3,5))
        self.assertEqual((len(vertices),r), (6,(-2,-3,-5,10)))
        with self.assertRaises(ValueError):
            complete_quadrilateral(lines, (2,3,-5))
        with self.assertRaises(ValueError):
            complete_quadrilateral(lines[:3]+[(2,1,0)], (1,2,3))

    def test_invalid(self):
        for parameters in [(1,1,2),(0,3,1),(2,0,0),(1.2,4,3)]:
            with self.assertRaises(ValueError):
                ribbons(*parameters)
        for k in [('31',0,0), ('22',0,1,0), ('4p',3), ('211',0)]:
            with self.assertRaises(ValueError):
                four_form(*k)
