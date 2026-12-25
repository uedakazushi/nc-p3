import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_triple import (
    Matrix, Y, Z, a, cancel, expand, flip, interpolation, l, p, q, ratio, roots,
    s, t, variation, w,
)


class TripleCollision(unittest.TestCase):
    def test_inverse(self):
        moments, b, parameter = interpolation()
        self.assertTrue((moments-Matrix([l, 0, a+l*sum(r*r for r in roots)/3])).expand().is_zero_matrix)
        self.assertEqual(b, [expand(a*(roots[(i+2) % 3]-roots[(i+1) % 3]))
                             for i in range(3)])
        self.assertEqual(parameter, l/a**3)
        self.assertEqual(cancel((b[1]-b[2])/(3*a)), p)
        self.assertEqual(cancel((b[2]-b[0])/(3*a)), q)

    def test_rigidity(self):
        self.assertEqual(variation(), (2*Z-Y**2, Y**3-3*Y*Z, Z**2/2))

    def test_charts(self):
        self.assertEqual(ratio(), w/t**2)
        self.assertEqual(ratio(s*t, 1/s, s**2*w), ratio())
        r = flip()
        r2 = flip(s*t, 1/s, s**2*w)
        self.assertTrue(all(cancel(r[j]-r2[i]) == 0 for i, j in enumerate((1, 0, 2, 3))))


if __name__ == "__main__":
    unittest.main()
