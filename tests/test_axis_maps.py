"""Exact checks of the second component and the dual involution on quartic maps."""

from itertools import combinations, product
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from axis_maps import degree_counts, missing_monomials, plucker_pair, support, tangent_count


class QuarticMaps(unittest.TestCase):
    def test_dual_planes(self):
        p, t, form, _, _, _ = plucker_pair()
        self.assertEqual((p*form*t).expand(), sp.zeros(4))
        for u in (p, t):
            self.assertEqual(u.T, -u)
            self.assertEqual((u[0, 1]*u[2, 3]-u[0, 2]*u[1, 3]+u[0, 3]*u[1, 2]).expand(), 0)
            self.assertEqual(u.rank(), 2)

    def test_annihilators(self):
        p, t, _, evaluate, a, b = plucker_pair()
        for m, v in [(p, b.col_join(-a)), (t, b.col_join(a))]:
            value = evaluate*m
            for i, j in combinations(range(4), 2):
                self.assertEqual((value[i, :]*v[j]-value[j, :]*v[i]).expand(), sp.zeros(1, 4))

    def test_conics(self):
        p, _, _, _, a, b = plucker_pair()
        variables = sorted(p.free_symbols, key=str)
        coordinates = [u**2 for u in variables]+[variables[0]*variables[1], variables[2]*variables[3]]
        self.assertEqual(sp.Matrix([[g.expand().coeff(f) for f in coordinates] for g in support(p)]).rank(), 6)
        u = p.subs({v: 0 for v in a.free_symbols})
        self.assertEqual(u.rank(), 2)
        self.assertEqual(p.subs({v: 0 for v in b.free_symbols}).rank(), 2)

    def test_finite_pushforward(self):
        z = sp.Symbol('z')
        self.assertEqual(sp.cancel((1+z)**4/(1-z**2)**4-1/(1-z)**4), 0)
        self.assertEqual([sp.expand((1+z)**4).coeff(z, j) for j in (0, 2, 4)], [1, 6, 1])

    def test_tangent(self):
        self.assertEqual(degree_counts(), (44, 48))
        outside = set(missing_monomials())
        self.assertEqual(outside, {tuple(1+2*(i in (a, b)) for i in range(4))
                                   for a, b in product((0, 1), (2, 3))})
        self.assertEqual(tangent_count(len(outside)), degree_counts()[1])

    def test_trace(self):
        # The socle pairing for the four squares has value one on permutations.
        pairs = list(product(range(4), repeat=2))
        matrix = sp.Matrix([[int(len({i, j, k, l}) == 4) for i, j in pairs] for k, l in pairs])
        self.assertEqual(matrix.rank(), 6)


if __name__ == '__main__':
    unittest.main()
