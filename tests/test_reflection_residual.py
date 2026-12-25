import sys
from pathlib import Path
import unittest

from sympy import cancel, eye

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_lifted_examples import a, fixed_polynomial
from reflection_residual import J, R, T, d, p, residual, value, x


class Residual(unittest.TestCase):
    def test_klein(self):
        for m in [J, R, J*R, T]:
            self.assertEqual((m*m + m.det()*eye(2)).applyfunc(cancel),
                             0*eye(2))
        self.assertEqual((J*R+R*J).applyfunc(cancel), 0*eye(2))
        self.assertEqual(value(J, 0), d)
        self.assertEqual(value(J, d), 0)
        self.assertEqual(value(J, d**2), -d)
        self.assertEqual(value(J, -d), d**2)

    def test_residual(self):
        self.assertEqual((fixed_polynomial().subs(a, d*d)
                          - (x*x-d*d)*residual()).expand(), 0)
        self.assertEqual(cancel(x*x*residual().subs(x, value(T, x))
                                - d*d*residual()), 0)

    def test_translation(self):
        # If Q has coordinate J(p), the residual pair after translation by b
        # has the two x-coordinates of Q+b and Q-b, where x(b)=d.
        q = value(J)
        def cubic(u):
            return u*(u-1)*(u-d*d)
        sum_x = cancel(2*((cubic(q)+cubic(d))/(q-d)**2+1+d*d-q-d))
        self.assertEqual(cancel(sum_x+d*d*(d*d-p*p-2*p)/p**2), 0)
        self.assertEqual(cancel(sum_x**2/4-4*cubic(q)*cubic(d)/(q-d)**4-d*d), 0)


if __name__ == "__main__":
    unittest.main()
