from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_three_unmarked import Y, example, p, repeated, verify


class SepticThreeUnmarked(unittest.TestCase):
    def test_split(self):
        self.assertEqual(verify(), (0, 0, 0))

    def test_allowed_collision(self):
        a, b = example(sp.I), example(-sp.I)
        self.assertEqual(a[0], -sp.Rational(1, 6))
        self.assertEqual(a[0], b[0])
        self.assertEqual({a[1], b[1]}, {2+2*sp.I, 2-2*sp.I})
        for row in (a, b):
            self.assertNotEqual(row[2], 0)
            self.assertEqual(row[3], sp.expand((Y+1)**2))

    def test_difference(self):
        diff = -(p*p+1)*(p**4-3*p*p+4)/(2*p**3*(p*p-1))
        self.assertEqual(sp.cancel(repeated(p)-repeated(-p)-diff), 0)


if __name__ == "__main__":
    unittest.main()
