from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_image import cases, covectors, dot, incidence, pencil


class PlaneNodeImage(unittest.TestCase):
    def test_crossratio(self):
        for point in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]:
            self.assertEqual(pencil(*point), (0, 0))
        x, y, z, t = sp.symbols("x y z t")
        f, g = pencil(x, y, z)
        self.assertEqual(sp.factor(sp.hessian(f-t*g, (x, y, z)).det()), 2*t*(t-1))

    def test_two_factors(self):
        self.assertEqual(incidence(*cases()[1]), (72, [
            ((0, 2, 31, 147), (0, 23, 52, 110)),
            ((0, 29, -2, 145), (0, 29, -23, 87))]))

    def test_transverse(self):
        l, m = covectors()
        a = cases()[1][0]
        self.assertEqual((dot(l, a), dot(m, a)), (0, 0))
        self.assertEqual(sp.Matrix([l, m]).rank(), 2)


if __name__ == "__main__":
    unittest.main()
