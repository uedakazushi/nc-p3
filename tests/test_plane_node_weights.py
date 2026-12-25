from pathlib import Path
import sys
import unittest
from math import prod
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_weights import coefficients, indices, nonresonant, quadric


class PlaneNodeWeights(unittest.TestCase):
    def test_partial_fractions(self):
        u = [1, 2, 3, 4, 5]
        w = indices(u)
        self.assertEqual(w, [15, -105, 280, -315, 126])
        self.assertTrue(nonresonant(w))
        self.assertTrue(coefficients(u, w).is_zero)
        self.assertEqual(indices([sp.S.One/x for x in u]), w)

    def test_quadric_equations(self):
        u = list(sp.symbols("u:5"))
        inv = [1/x for x in u]
        w = list(sp.symbols("w:4"))
        w.append(1-sum(w))
        p = coefficients(u, w)
        for v, shift, scalar in ((u, 3, 1), (inv, 0, prod(u))):
            l, q = quadric(v, w)
            linear = sum(a*b for a, b in zip(v, w))
            self.assertEqual(sp.cancel(p.nth(shift)+scalar*l), 0)
            self.assertEqual(sp.cancel(p.nth(1 if shift == 0 else 2)-scalar*(q-l*linear)), 0)

    def test_boundary(self):
        a, b = sp.symbols("a b")
        l, q = quadric([1-b, a-1], [a, b])
        self.assertEqual(sp.expand(l), 0)
        self.assertEqual(sp.factor(q-(1-a)*(1-b)*(a+b)), 0)


if __name__ == "__main__":
    unittest.main()
