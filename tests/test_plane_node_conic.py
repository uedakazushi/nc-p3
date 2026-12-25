from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_conic import matrix, tangent, z


class PlaneNodeConic(unittest.TestCase):
    def test_tangent(self):
        roots = sp.symbols("a:4")
        f = sp.Poly(sp.prod(z-r for r in roots), z)
        x, y, w = sp.symbols("x y w")
        conic = f.nth(0)*x*x+f.nth(1)*x*y+f.nth(2)*x*w+f.nth(3)*y*w+f.nth(4)*w*w
        self.assertEqual(sp.expand(conic.subs({x: 1, y: z, w: z*z})-f.as_expr()), 0)
        gradient = sp.Matrix([[conic.diff(i).subs({x: 0, y: 1, w: 0}) for i in (x, w)]])
        self.assertEqual(sp.expand((gradient*tangent(roots))[0]), 0)

    def test_all_pairs(self):
        for roots in ([1, 2, 3, 4, 5], [0, 2, 3, 4, 5], [-7, -1, 3, 5, 12]):
            m, pairs = matrix(roots)
            self.assertNotEqual(m.det(), 0)
            self.assertEqual(m*m, -m.det()*sp.eye(2))
            for a, b in pairs:
                self.assertEqual((m*a).row_join(b).det(), 0)


if __name__ == "__main__":
    unittest.main()
