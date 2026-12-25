from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_vertical import matrices, verify


class PlaneNodeVertical(unittest.TestCase):
    def test_projection(self):
        self.assertEqual(verify(), (3, 2, [1, sp.Symbol("t")]))

    def test_conic(self):
        points = [-3, 4, 5, 17, 23, 29]
        a, _ = matrices(points)
        for i, z in enumerate(points):
            x, y, w = a.col(i)
            self.assertEqual(x*w-y*y, 0)
            self.assertEqual(y/x, z)
        self.assertEqual(a.rank(), 3)

    def test_local_residue(self):
        u, v, b, c = sp.symbols("u v b c")
        value = (2*u)**2/(u**2*(b+c*u**2))*v/(2*u)
        self.assertEqual(sp.residue(value, u, 0), 2*v/b)


if __name__ == "__main__":
    unittest.main()
