import unittest

import sympy as sp
from computations import negative_cusp_family as family


class CuspFamily(unittest.TestCase):
    def test_chart(self):
        self.assertEqual([sp.cancel(g) for g in family.chart_checks()], [0]*14)

    def test_node(self):
        self.assertEqual([sp.cancel(g) for g in family.node_checks()], [0]*8)

    def test_unit(self):
        self.assertEqual([sp.cancel(g) for g in family.unit_checks()], [0]*4)

    def test_contacts(self):
        # At the mixed cusp both additional points approach the node.
        s = sp.Symbol('s')
        for m in range(1, 8):
            for i in range(1, 9):
                p, H, N = family.coords(s**m, sp.Integer(1), s**i, 2*s**i)
                self.assertEqual(sp.cancel(p), 3)
                self.assertEqual(sp.cancel(s**i*N).expand(), 2*s**(2*i)-s**m)
                self.assertEqual(sp.cancel(s**i*H).expand(), 2*s**(2*i)+s**m)
