import unittest

import sympy as sp
from computations import negative_cusp_marks as cusp


class CuspMarks(unittest.TestCase):
    def test_mixed(self):
        self.assertEqual([sp.cancel(g) for g in cusp.mixed_checks()], [0]*7)

    def test_separate(self):
        self.assertEqual([sp.cancel(g) for g in cusp.separate_checks()], [0]*5)

    def test_forbidden(self):
        u, v = cusp.mixed(cusp.d, cusp.p, cusp.r)
        self.assertEqual(sp.cancel(1/u-1/v-1+cusp.p*cusp.r), 0)

    def test_partial_sums(self):
        A, B = cusp.project()
        self.assertEqual([sp.degree(f, cusp.T) for f in (A, B)], [4, 3])
        self.assertEqual(sp.cancel((B/cusp.T).subs(cusp.n, cusp.T**2*cusp.d**2)), 0)
