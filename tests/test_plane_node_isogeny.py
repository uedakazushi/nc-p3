from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_isogeny import jet, mixed


class PlaneNodeIsogeny(unittest.TestCase):
    def test_velocity(self):
        a, b, c, d, e, f = sp.symbols("a b c d e f")
        self.assertEqual(jet(), [d, 2*e-a, f-2*b, -c])

    def test_integrability(self):
        u, w, ux, uy, wx, wy = sp.symbols("u w ux uy wx wy")
        self.assertEqual(mixed(), {ux: u**2, uy: u*w, wx: u*w, wy: w**2})


if __name__ == "__main__":
    unittest.main()
