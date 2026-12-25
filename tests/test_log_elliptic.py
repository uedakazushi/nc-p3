import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_elliptic import avoid, cubic, direction, duplication, expand, symbols


class Difference(unittest.TestCase):
    def test_infinities(self):
        self.assertEqual(cubic(), 0)
        self.assertEqual(duplication(), (0, 0, 0))

    def test_excluded(self):
        u, A = symbols("u A")
        self.assertEqual(avoid(), (-3*u**2-4*A, 0))

    def test_directions(self):
        t = symbols("z:4")
        d = direction()
        self.assertEqual(expand(sum(d)), 0)
        for i in range(3):
            self.assertEqual(expand(d[i]-d[i+1]), t[i]-t[i+1])


if __name__ == "__main__":
    unittest.main()
