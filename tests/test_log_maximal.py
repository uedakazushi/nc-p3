import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from log_maximal import a, c, h, local_algebras, pair, socles, v, x, y


class MaximalQuotients(unittest.TestCase):
    def test_local_types(self):
        for i in (1, -1):
            f, g = local_algebras(i)
            for j in (1, -1):
                self.assertEqual(f.subs(x, h*j).expand(), 0)
                self.assertEqual(f.diff(x).subs(x, h*j).expand(), int(i == j))
                self.assertEqual(g.subs(x, h*j), y*int(i == j))
            self.assertEqual(socles(i), (1/(4*h**2), i/(2*h)))

    def test_independent_curves(self):
        self.assertEqual(pair(), ((a, c, -a-c, 0), v))
        for u in [0, 1, 3]:
            self.assertEqual(pair(1, 1, u), ((1, 1, -2, 0), u))
            self.assertEqual(pair(1, 3, u), ((1, 3, -4, 0), u))


if __name__ == "__main__":
    unittest.main()
