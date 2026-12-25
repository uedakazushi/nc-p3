"""Ten-point configurations and their K3 intersection forms."""

from collections import Counter
import unittest

import sympy as sp

from computations.reflection_ten_conics import (configuration, fiber_dimension,
                                                 intersections, pentahedron, rows)


class TenNodes(unittest.TestCase):
    def test_all_rows(self):
        dims = Counter(fiber_dimension(configuration(lines)) for _, lines in rows())
        self.assertEqual(dims, {0: 11, 1: 2, 4: 1})

    def test_pairings(self):
        for _, lines in rows():
            k = len(lines)
            g = configuration(lines)
            gram, B = intersections(g)
            valences = list(g*sp.ones(k, 1))
            self.assertEqual(list(gram*B), [4, k-4]+[0]*k+[v-2 for v in valences])
            self.assertEqual(B.dot(gram*B), 2*k-16)

    def test_one_parameter(self):
        for _, lines in rows():
            k = len(lines)
            g = configuration(lines)
            if fiber_dimension(g) != 1:
                continue
            gram, B = intersections(g)
            high = [int(v == 3) for v in g*sp.ones(k, 1)]
            fixed = sp.Matrix([0, 0] + high + [1-v for v in high])
            self.assertEqual(gram*(B-fixed), sp.zeros(2+2*k, 1))

    def test_five(self):
        g, = [configuration(lines) for _, lines in rows() if len(lines) == 5]
        self.assertEqual(sorted(g*sp.ones(5, 1)), [1, 1, 2, 2, 2])

    def test_triangles(self):
        g, = [configuration(lines) for name, lines in rows() if name == 'A_7^+']
        self.assertEqual(g*g, 2*sp.eye(6)+g)
        gram, B = intersections(g)
        for i in range(6):
            e = sp.eye(14)[:, 2+i]
            ep = sp.eye(14)[:, 8+i]
            self.assertEqual(B.dot(gram*(e-ep)), 0)

    def test_pentahedron(self):
        m = pentahedron()
        self.assertEqual(m.shape, (40, 35))
        self.assertEqual(m.to_DM().rank(), 30)


if __name__ == '__main__':
    unittest.main()
