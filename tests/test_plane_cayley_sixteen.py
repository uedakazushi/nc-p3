from collections import Counter
from itertools import combinations
from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_sixteen import (
    check, projected_nodes, incidence, linear, X, DX, V, G, DG,
)


class ProjectionTest(unittest.TestCase):
    def test_nodes(self):
        self.assertEqual(check(), (3,)*16)

    def test_design(self):
        nodes = dict(projected_nodes())
        planes = [set(k for k, n in nodes.items() if linear(n) == 0)]
        planes += [set(k for k in nodes if incidence(set(p), k))
                   for p in combinations(range(6), 2)]
        self.assertEqual(Counter(map(len, planes)), {6: 16})
        self.assertEqual({len(a & b) for a, b in combinations(planes, 2)}, {2})
        self.assertEqual(set(Counter(k for p in planes for k in p).values()), {6})

    def test_quadratic(self):
        y = sp.Matrix([0, 1, 2, 4, 8])
        s = sp.Symbol('s')
        a = G.subs(dict(zip(V, s*X+y)))
        b = dict(zip(V, y))
        self.assertEqual(a.expand(), (linear(y)*s*s+DG.subs(b).dot(X)*s+G.subs(b)).expand())
