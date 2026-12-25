from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_trace import verify


class PlaneNodeTrace(unittest.TestCase):
    def test_iterates(self):
        self.assertEqual(verify(), (75, [71, 564, 49], 491))

    def test_push(self):
        a, b, c, d, x, y = sp.symbols("a b c d x y")
        h = (a*x+b)/(c*x+d)
        inv = (d*y-b)/(a-c*y)
        middle = sp.cancel((h.diff(x)*x).subs(x, inv))
        self.assertEqual(sp.factor(middle-(d*y-b)*(a-c*y)/(a*d-b*c)), 0)
        quadratic = sp.expand((c*y-a)*(d*y-b))
        r, s, t = [quadratic.coeff(y, k) for k in (2, 1, 0)]
        cross = s**2/(s**2-4*r*t)
        self.assertEqual(sp.factor(cross-((a*d+b*c)/(a*d-b*c))**2), 0)

    def test_residue(self):
        h, x = sp.symbols("h x")
        self.assertEqual(sp.cancel(sum(x**i/h**(i+1) for i in range(3))
                                   - (1-x**3/h**3)/(h-x)), 0)


if __name__ == "__main__":
    unittest.main()
