from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_product import constraints, verify
from plane_node_pencil import plane, pencil_j, FRAME


class PlaneNodeProduct(unittest.TestCase):
    def test_vertical(self):
        rows, determinant = verify()
        self.assertEqual(rows.rank(), 2)
        self.assertNotEqual(determinant, 0)

    def test_collinear(self):
        rows, _ = constraints()
        a, b, x, y, u, v = sp.symbols("a b x y u v")
        self.assertEqual(rows.subs({u: 2*x-a, v: 2*y-b}).rank(), 1)

    def test_projection(self):
        a = plane([0, 3, 7, 12])
        b = plane([2, 5, 13, 31])
        c = tuple(2*x+3*y for x, y in zip(a, b))
        self.assertEqual(pencil_j(a, FRAME[:3]+[b]), pencil_j(a, FRAME[:3]+[c]))


if __name__ == "__main__":
    unittest.main()
