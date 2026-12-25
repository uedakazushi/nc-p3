import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from harmonic_poncelet import Matrix, cancel, h, k, nodal, pencil, r, s, step, t, tangency


class PonceletPair(unittest.TestCase):
    def test_cyclic(self):
        f = pencil()
        self.assertTrue((f-f.T).expand().is_zero_matrix)
        self.assertEqual(cancel(f.det()+t*(t-1)*(t-k)), 0)
        for b in [0, 1]:
            for v in (0, 1):
                self.assertEqual(f.subs({k: b, t: v}).rank(), 2)

    def test_nodal(self):
        self.assertEqual(cancel(nodal().det()+t*(t-1)**2), 0)
        self.assertEqual(cancel(tangency()-(r**2-step().trace()*r*s+s**2-4*h/(h-1)**2)), 0)

    def test_hexagon(self):
        m = step().subs(h, -3)
        self.assertEqual(m**3, -Matrix.eye(2))
        self.assertEqual(m**6, Matrix.eye(2))
        self.assertTrue(all(m**n != Matrix.eye(2) for n in range(1, 6)))


if __name__ == "__main__":
    unittest.main()
