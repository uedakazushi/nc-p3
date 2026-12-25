import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from product_lifts import (  # noqa: E402
    CONIC, FIRST, MONOMIALS, U, X, affine_ideal, central_certificate,
    central_matrix, minors, trace_free, unstable, vector_field,
)


class TestProductLifts(unittest.TestCase):
    def test_unstable_lines(self):
        self.assertEqual(unstable(), ([CONIC.subs(X[0], 1)], 5))

    def test_central_lifts(self):
        self.assertEqual(central_certificate(), (15, 15, 15))

    def test_trace(self):
        m = central_matrix()
        for j in range(5):
            f = sp.Matrix([MONOMIALS])*m.col(j)
            self.assertEqual(sp.expand(sum(sp.diff(f[0], x, u)
                                           for x, u in zip(X, U, strict=True))), 0)

    def test_euler(self):
        m = sp.Matrix([[2, 1, -3, 0, 0], [0, 2, 1, -3, 0], [0, 0, 2, 1, -3]])
        # The chosen lifts replace x1^2 by x0*x2, changing the
        # middle component by the conic, even for an Euler term.
        euler = sp.Matrix(X)*(2*X[0]+X[1]-3*X[2])
        self.assertEqual(trace_free(euler), sp.zeros(6, 3))
        correction = trace_free(sp.Matrix([0, CONIC, 0]))
        self.assertEqual(vector_field(FIRST+m), vector_field(FIRST)+correction)

    def test_kernel_lifts(self):
        u, v = sp.Matrix(U), sp.Matrix([2, 3, 5])
        sharp = sp.hessian(CONIC, X)/2
        x = sp.Matrix(X)
        col = central_matrix()[:, :3]*v
        value = (sp.Matrix([MONOMIALS])*col)[0]
        want = 4*CONIC*v.dot(u)-2*x.dot(u)*x.dot(sharp*v)
        self.assertEqual(sp.expand(value-want), 0)
        self.assertEqual(col, trace_free(CONIC*v)*u)

    def test_bad_chart(self):
        with self.assertRaises(ValueError):
            affine_ideal(central_matrix(FIRST, FIRST))
        with self.assertRaises(ValueError):
            list(minors(sp.zeros(3, 4)))


if __name__ == "__main__":
    unittest.main()
