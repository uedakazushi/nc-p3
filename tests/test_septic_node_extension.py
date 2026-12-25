from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_node_extension import anti, b, example, normalization, v, x, y


class NodeExtension(unittest.TestCase):
    def test_mark(self):
        self.assertEqual(anti(), -29*x*y/6)
        self.assertNotEqual(b**2, 4)
        self.assertEqual(2**3+4*b+2, 4)

    def test_node(self):
        f = sp.Poly(example(), v)
        self.assertEqual(f.degree(), 6)
        self.assertEqual(f.gcd(f.diff()).monic().as_expr(), v-1)

    def test_torus(self):
        m = normalization()
        self.assertEqual(m.applyfunc(lambda p: p.subs(sp.Symbol("t"), 0)).rank(), 1)


if __name__ == "__main__":
    unittest.main()
