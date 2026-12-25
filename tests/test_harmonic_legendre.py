import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from harmonic_legendre import (
    a, b, branch, cancel, cusp, expand, h, image, l, nodal, parameters, two_pairs, u,
)


class HarmonicNormalization(unittest.TestCase):
    def test_markings(self):
        self.assertEqual(branch(), 0)
        self.assertEqual(two_pairs(*parameters()), (a, b))
        self.assertEqual(parameters(*two_pairs(l, h)), (l, h))
        self.assertEqual(parameters(*reversed(two_pairs(l, h))), (1/l, h/l))

    def test_cusp(self):
        line, d, residual = image()
        self.assertEqual(residual, 0)
        self.assertEqual(expand(line-4*(h+3)**2), 0)
        self.assertEqual(abs(cancel(d/((h-1)*(h+3)**3))), 16)
        self.assertEqual(cusp(-3), (64, 18, -27))

    def test_order(self):
        r = (1+u)/(1-u)
        self.assertEqual(cancel(nodal(r**2)-u-1/u), 0)
        self.assertEqual(nodal(-3), 1)
        self.assertEqual(cancel((u**3+1)/(u+1)), u**2-u+1)


if __name__ == "__main__":
    unittest.main()
