from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_three_gluing import discriminants, g, generic, special


class SepticThreeGluing(unittest.TestCase):
    def test_generic(self):
        self.assertEqual(generic(), 0)

    def test_special(self):
        self.assertEqual(special(), (0, 0))

    def test_cubics(self):
        d, both = discriminants()
        self.assertEqual(sp.expand(d+4*g**2*(g-2)**2*(4*g**2+4*g+3)), 0)
        self.assertEqual(both, 4*g**2)


if __name__ == "__main__":
    unittest.main()
