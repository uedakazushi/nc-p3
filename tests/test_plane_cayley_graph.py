"""The graph, base curve, fixed points, and rank-one local chart."""

from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_graph import (KLEIN, VERTEX, X, blowup_chart, compose,
                                equations, involution, octad, rank)


class CubicGraphTest(unittest.TestCase):
    def test_graph(self):
        self.assertEqual((equations(X)*sp.Matrix(involution())).expand(), sp.zeros(3, 1))
        self.assertEqual((equations(involution())*sp.Matrix(X)).expand(), sp.zeros(3, 1))
        y = compose()
        exceptional = sp.cancel(y[0]/X[0])
        self.assertEqual(sp.total_degree(exceptional), 8)
        self.assertTrue(all(sp.expand(x*exceptional-v) == 0 for x, v in zip(X, y)))

    def test_base_curve(self):
        for g in involution():
            value = sp.expand(g.xreplace(dict(zip(X, VERTEX))))
            self.assertEqual(sp.rem(value, KLEIN), 0)

    def test_fixed(self):
        for p in octad():
            m = equations(p)
            self.assertEqual(rank(m.tolist()), 3)
            self.assertEqual(rank([(m*sp.Matrix(p)).T.tolist()[0]]), 0)

    def test_chart(self):
        chart = blowup_chart()
        self.assertEqual(chart[0, 0], 1)
        self.assertEqual(chart, chart[:, 0]*chart[0, :])


if __name__ == '__main__':
    unittest.main()
