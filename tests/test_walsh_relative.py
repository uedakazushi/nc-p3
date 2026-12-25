"""Syzygies and the linked pencil in integral nodal and cuspidal examples."""

from pathlib import Path
from itertools import combinations_with_replacement
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_relative import Z, coordinates, frame, hilbert, syzygy


class IntegralExamples(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.examples = {mode: syzygy(mode) for mode in ['node', 'cusp']}

    def test_section_ranks(self):
        for mode in self.examples:
            self.assertEqual(hilbert(mode), [4, 10, 20, 32])

    def test_relation(self):
        for matrix, relation, _ in self.examples.values():
            self.assertEqual(matrix.to_DM().rank(), 11)
            self.assertEqual((matrix*relation.reshape(12, 1)).expand(), sp.zeros(11, 1))
            self.assertEqual(relation.to_DM().rank(), 3)

    def test_vertex(self):
        for _, relation, v in self.examples.values():
            self.assertEqual((v.T*relation).expand(), sp.zeros(1, 3))
            self.assertEqual(max(sp.degree(x, Z) for x in v), 8)
            self.assertTrue(sp.gcd_list(list(v)).is_number)

    def test_node(self):
        v = self.examples['node'][2]
        self.assertEqual(v.subs(Z, 0), v.applyfunc(lambda x: x.coeff(Z, 8)))
        self.assertNotEqual(v.subs(Z, 0), sp.zeros(4, 1))

    def test_cusp(self):
        v = self.examples['cusp'][2]
        self.assertEqual(v.applyfunc(lambda x: x.coeff(Z, 7)), sp.zeros(4, 1))

    def test_common_quartics(self):
        def fourth(v):
            return [sp.prod(p) for p in combinations_with_replacement(v, 4)]
        for mode, (_, _, vertex) in self.examples.items():
            a = coordinates(fourth(frame(mode)), 32, mode)
            polys = [sp.Poly(x, Z) for x in fourth(vertex)]
            b = sp.Matrix([[p.nth(i) for p in polys] for i in range(33)])
            self.assertEqual(b.to_DM().rank(), 32)
            self.assertEqual(a.col_join(b).to_DM().rank(), 33)


if __name__ == '__main__':
    unittest.main()
