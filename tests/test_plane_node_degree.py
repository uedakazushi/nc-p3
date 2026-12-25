from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_degree import check_weights, fiber


class PlaneNodeDegree(unittest.TestCase):
    def test_intersection(self):
        h, k = sp.symbols("h k")
        form = sp.expand((h+k)**4*(2*h**2)*(2*k**2))
        self.assertEqual(form.coeff(h, 4).coeff(k, 4), 24)

    def test_inverse(self):
        self.assertEqual(check_weights(), [1]*8+[4]*4)
        ring, points = fiber()
        self.assertEqual(len(points), 24)
        for u in points:
            inv = [1/x for x in u]
            self.assertNotEqual(inv, u)
            self.assertIn(inv, points)


if __name__ == "__main__":
    unittest.main()
