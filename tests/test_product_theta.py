import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from product_theta import (  # noqa: E402
    U, alternate, presentation, quintic, recover, tangent_cup,
)


class TestProductTheta(unittest.TestCase):
    def test_quintic(self):
        m = presentation()
        self.assertEqual(sp.Poly(m.det(method="domain-ge"), *U), quintic())

    def test_two_pencils(self):
        m = presentation()
        p, q, v = recover(m)
        p2, q2, v2 = recover(m.T)
        self.assertEqual(p, sp.eye(5)[:, :3])
        self.assertEqual(v, sp.eye(5)[:, 3:])
        self.assertEqual(q, sp.Matrix([[0, 0, -1], [0, 2, 0], [-1, 0, 0]]))
        self.assertEqual(sp.Matrix.hstack(q.reshape(9, 1), q2.reshape(9, 1)).rank(), 2)
        self.assertEqual(p2.T*v2, sp.zeros(3, 2))
        self.assertEqual(alternate(m.T).rank(), 14)

    def test_change_of_frame(self):
        m = presentation()
        a, b = sp.eye(5), sp.eye(5)
        a[0, 3], a[4, 0], b[0, 3], b[1, 2] = 1, 3, 7, -11
        psi, q, pencil = recover(m)
        phi, r, w = recover(a*m*b)
        self.assertEqual(sp.Matrix.hstack(a*pencil, w).rank(), 2)
        self.assertEqual(q, r)
        self.assertEqual(sp.Matrix.hstack(psi, a.T*phi).rank(), 3)

    def test_coefficient_pairing(self):
        q = sp.diag(*U)
        self.assertEqual(sp.cancel(tangent_cup(q).det()/q.det()**2), -65536)
        a = sp.Matrix([[2, 1, 0], [1, 0, 3], [0, 3, -5]])
        self.assertEqual(tangent_cup(a).det(), -65536*a.det()**2)

    def test_non_unique(self):
        with self.assertRaises(ValueError):
            recover(sp.diag(*U, *U[:2]))
        with self.assertRaises(ValueError):
            alternate(sp.eye(5))
        with self.assertRaises(ValueError):
            alternate(sp.eye(4))


if __name__ == "__main__":
    unittest.main()
