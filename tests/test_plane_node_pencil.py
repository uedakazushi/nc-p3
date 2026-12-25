from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_pencil import FRAME, plane, pencil_j, j4, verify


class PlaneNodePencil(unittest.TestCase):
    def test_quotients(self):
        self.assertEqual(verify(), (2880, 2880))

    def test_infinity(self):
        x = (0, 2, 7, 11)
        b = plane([i*i for i in x])
        for k in range(4):
            t = [(z, 1) for j, z in enumerate(x) if k != j]+[(1, 0)]
            self.assertEqual(pencil_j(plane(x), FRAME[:k]+FRAME[k+1:]+[b]), j4(t))

    def test_cremona(self):
        a, b, c = sp.symbols("a b c")
        h = sp.Matrix([[0, c, b], [c, 0, a], [b, a, 0]])
        self.assertEqual(h.det(), 2*a*b*c)


if __name__ == "__main__":
    unittest.main()
