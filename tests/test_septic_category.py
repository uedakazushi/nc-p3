"""Geometric input and center on the entire bielliptic septic component Bi_7."""
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from septic_category import Outside, category, kernel, key, project
from septic_inverse import ordered_edge
from verify_septic_category import central, quadrics
from verify_septic_twist_classes import DELTA

COMMON = (0,0,0,0,0,0,1,0)
GENERAL = (1,1,2,3,5,7,11,13)


class SepticCategoryTests(unittest.TestCase):
    def test_quartic(self):
        central()

    def test_polar(self):
        self.assertEqual(sp.expand(quadrics()-DELTA.as_expr()), 0)

    def test_bell_point(self):
        q, p = project(COMMON)
        a = category(q, p)
        self.assertEqual(len(a), 1)
        self.assertEqual(category(q[::-1], p[::-1]), a)
        self.assertNotEqual(category(*project((0,0,1,0,0,0,1,0))), a)

    def test_order_forgotten(self):
        q, p = project(GENERAL)
        a = category(q, p)
        self.assertEqual(len(a), 2)
        self.assertEqual(key(ordered_edge(GENERAL[:-1]+(-13,))), a)
        self.assertEqual(category(q, p[::-1]), a)

    def test_input(self):
        q, p = project(COMMON)
        with self.assertRaisesRegex(ValueError, 'rational'):
            kernel([q[0]*1.0, *q[1:]], p)
        with self.assertRaisesRegex(ValueError, 'distinct'):
            kernel(q, [p[0]]*2)
        with self.assertRaisesRegex(Outside, 'Dependent'):
            kernel([q[0], q[1], q[1]], p)
        with self.assertRaisesRegex(Outside, 'secant'):
            kernel([q[1], q[2], sp.eye(5)[:, 0]*sp.eye(5)[0, :]], p)
        with self.assertRaises(Outside):
            category(*project((0,1,0,0,1,0,1,0)))


if __name__ == '__main__':
    unittest.main()
