from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_pencil_vertices import a, k, r, check_vertex, check_difference, group


class ReflectionPencilVertices(unittest.TestCase):
    def test_vertex(self):
        self.assertEqual(check_vertex(), (0, 0, 0))

    def test_third_net(self):
        transform = ((2*a**3-3*k*a**2+1).subs(a, k-1/r))*r**3
        self.assertEqual(sp.expand(transform-(1-k**3)*r**3-3*k*r+2), 0)
        self.assertEqual(check_difference(), (0, 0, 0))

    def test_group(self):
        g = group()
        self.assertEqual(g.order(), 192)
        self.assertTrue(g.is_transitive())
        for p in g.generate():
            self.assertEqual(sum(p(2*i) % 2 for i in range(4)) % 2, 0)
            for i in range(4):
                self.assertEqual(p(2*i) ^ p(2*i+1), 1)
