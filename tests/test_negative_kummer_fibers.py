import unittest

import sympy as sp
from computations import negative_kummer_fibers as fiber


class KummerFibers(unittest.TestCase):
    def test_relations(self):
        self.assertEqual([sp.cancel(g) for g in fiber.invariants()], [0]*19)

    def test_degree(self):
        self.assertEqual(list(fiber.dimensions()), [3, 7])

    def test_diagonal(self):
        a = fiber.a
        for b in [a, -a]:
            T, W, v = fiber.anticanonical(a, b)
            self.assertEqual(T, 0)
            self.assertEqual(v, 2*W*b/a)

    def test_branch(self):
        S, T = sp.symbols('S T')
        self.assertEqual(sp.expand(16*S*(T**2+4*S)-(8*S+T**2)**2), -T**4)

    def test_no_fixed_point(self):
        J, L, M = sp.symbols('J L M')
        self.assertEqual(list(sp.groebner([J, L, M, L*M-(1-J**2)**2], J, L, M)), [1])
