import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from product_frame import (  # noqa: E402
    FIRST_Q, MARKS, SECOND_Q, U, WEIGHTS, check_cubic, complement,
    frame_check, matching_action, matrix, polarization,
)


class TestProductFrame(unittest.TestCase):
    def test_reconstruction(self):
        self.assertEqual(frame_check(), ((66, 66), (15, 15), (15, 15), 14, 14))

    def test_frame_and_apolarity(self):
        metric = sp.eye(3)+sp.ones(3)
        for q in (FIRST_Q, SECOND_Q):
            for p in MARKS:
                self.assertEqual((p.T*q*p)[0], 0)
            d, b = complement(q)
            for a in [d, b]+[polarization().diff(x) for x in U]:
                self.assertEqual((a*q).trace(), 0)
            for p in MARKS:
                v = metric.inv()*p
                self.assertEqual((v.T*b*v)[0], 0)

    def test_cubic_and_transpose(self):
        form = sum(c*x.dot(sp.Matrix(U))**3 for c, x in
                   zip(WEIGHTS, MARKS, strict=True))
        for m in [matrix(), matrix().T]:
            self.assertEqual(sp.hessian(form, U)/6, m[:3, :3])
        with self.assertRaises(ValueError):
            check_cubic(U[0]**2)
        self.assertLess(check_cubic(U[0]**3)[0], 15)

    def test_three_conics(self):
        a, b = sp.symbols("a b")
        f = (a*FIRST_Q+b*SECOND_Q).det()
        self.assertEqual(sp.expand(f+2*(a+2*b)*(2*a-3*b)*(3*a-b)), 0)
        for r, s in [(-2, 1), (3, 2), (1, 3)]:
            self.assertEqual((r*FIRST_Q+s*SECOND_Q).rank(), 2)

    def test_hesse_pair(self):
        v = sp.symbols("v")
        x, y, z = U
        t = sp.hessian(x**3+y**3+z**3-3*v*x*y*z, U)/6
        o = t.subs({x: 1, y: -1, z: 0})
        self.assertEqual(o*sp.Matrix([v, v, -2]), sp.zeros(3, 1))
        self.assertEqual(sp.expand(4*t.det()+v**2*(x**3+y**3+z**3)
                                    -(4-v**3)*x*y*z), 0)

    def test_permutations(self):
        self.assertEqual(matching_action(), (6, 24))


if __name__ == "__main__":
    unittest.main()
