"""Exact determinant witnesses for both maximal types on each side."""
import unittest

from sympy import I, sqrt

from computations.verify_ore_roots import check, examples


class SixLineRoots(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = {name: check(points) for name, points in examples().items()}

    def test_no_triple(self):
        self.assertEqual([result[0] for result in self.results.values()], [0]*4)

    def test_conics(self):
        self.assertEqual([result[1] for result in self.results.values()],
                         [-320-144*sqrt(5), -3*sqrt(3)*I, 0, 0])

    def test_non_tangent_cases(self):
        self.assertEqual(self.results["icosahedron"][3], [6]*10)
        self.assertEqual(self.results["two triangles"][3], [2]*6)

    def test_tangent_cases(self):
        self.assertEqual(self.results["octahedron"][3], [4]*6)
        self.assertEqual(self.results["hexagon"][3], [0, 2, 2, 2])
