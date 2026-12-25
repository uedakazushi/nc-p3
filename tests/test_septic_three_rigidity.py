from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_three_rigidity import d, invariants, reflection_classes, vectors


class SepticThreeRigidity(unittest.TestCase):
    def test_vectors(self):
        self.assertEqual(len(vectors()), 6)
        self.assertTrue(all(a.count(0) == 2 for a in vectors()))

    def test_group(self):
        size, classes = reflection_classes()
        self.assertEqual((size, classes), (48, [3, 6]))
        self.assertEqual(sp.Rational(size*8, 3*2), 64)

    def test_modulus(self):
        self.assertEqual(invariants(), (-sp.S.Half, -2, d))


if __name__ == "__main__":
    unittest.main()
