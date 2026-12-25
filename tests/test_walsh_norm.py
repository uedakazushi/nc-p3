"""The norm and projection comparison in dimension five."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_norm import (
    GRAM, PROJECTION, Q, V, cone, coordinate_plane, coordinate_ranks, pole,
    projected_tangency, specialization_table,
)


class NormCones(unittest.TestCase):
    def test_tangent_elimination(self):
        w = coordinate_plane()[-1]
        s = PROJECTION*w
        lift, projected = projected_tangency(w)
        self.assertEqual((PROJECTION*lift).applyfunc(sp.cancel), sp.eye(5))
        self.assertEqual((w.T*GRAM*lift).applyfunc(sp.cancel), sp.zeros(1, 5))
        self.assertEqual((projected*(s.T*Q*s)[0]-cone(Q, s)).applyfunc(sp.cancel), sp.zeros(5))

    def test_vertex(self):
        w = coordinate_plane()[-1]
        s = PROJECTION*w
        c = cone(Q, s)
        self.assertEqual(c.rank(), 4)
        self.assertEqual((c*s).expand(), sp.zeros(5, 1))
        self.assertEqual((s.T*Q*s)[0].expand(), (-pole(w)**2/2).expand())

    def test_isotropic(self):
        w = sp.eye(6)[:, 1]
        with self.assertRaises(ValueError):
            projected_tangency(w)
        self.assertEqual(cone(Q, PROJECTION*w).rank(), 1)

    def test_kernel_ranks(self):
        table = []
        for k, a, b in specialization_table():
            self.assertEqual(a*k, sp.zeros(5, k.cols))
            table.append((a.rank(), b.rank()))
            self.assertEqual(b.rank(), a.rank()-k.cols+(k.T*GRAM*k).rank())
            for y in a.T.nullspace():
                self.assertEqual(b*y, sp.zeros(5, 1))
        self.assertEqual(table, [(5, 5), (5, 4), (4, 4), (4, 3), (4, 2)])

    def test_coordinate_subspaces(self):
        self.assertEqual(coordinate_ranks(), {(5, 4), (4, 2), (4, 4)})

    def test_no_common_null_direction(self):
        v = sp.Matrix(sp.symbols('v:6'))
        self.assertEqual((PROJECTION.T*Q*PROJECTION+GRAM*V*V.T*GRAM/2), GRAM)
        self.assertEqual(pole(v), v[0]+v[5])


if __name__ == '__main__':
    unittest.main()
