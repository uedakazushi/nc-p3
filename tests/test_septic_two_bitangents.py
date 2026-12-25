from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_bitangents import genus_defect, involution_counts, lines


class SepticBitangents(unittest.TestCase):
    def test_fermat(self):
        ordinary, contact = lines()
        self.assertEqual(involution_counts(ordinary), (0, 8))
        self.assertEqual(involution_counts(contact), (4, 4))

    def test_defects(self):
        self.assertEqual(genus_defect(4, 3), 6 + 2*8 + 2*4)
        self.assertEqual(genus_defect(2, 2), 1 + 6)

    def test_tangent_pair(self):
        import sympy as sp
        x, a, b = sp.symbols("x a b")
        f = a*x**2 + b*x**3
        opposite = -f.subs(x, -x)
        self.assertEqual(sp.expand(f-opposite), 2*a*x**2)


if __name__ == "__main__":
    unittest.main()
