import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from quantum_geometric import brackets, charts, ranks, symbols, tensor_rank


class GeometricQuotient(unittest.TestCase):
    def test_tangent(self):
        self.assertEqual(ranks(), (12, 9, 3, 9))
        self.assertEqual(tensor_rank(), 12)

    def test_cone(self):
        self.assertTrue(brackets().expand().is_zero_matrix)

    def test_transition(self):
        z, t = symbols("z t")
        u, v, w = charts()
        self.assertEqual((u, v, w), (z, z*t, z*t*t))
        self.assertEqual(v*v, u*w)
        self.assertEqual(w.subs(z, 0), 0)


if __name__ == "__main__":
    unittest.main()
