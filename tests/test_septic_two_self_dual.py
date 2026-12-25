from pathlib import Path
import sys
import unittest
from sympy import I

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_self_dual import fixed_points, inversion, preserving_both, quotient


class SepticSelfDual(unittest.TestCase):
    def test_generic_example(self):
        self.assertEqual(preserving_both(), [(1, 2, 5)])
        self.assertEqual(inversion(), [0, 0])

    def test_fourth_root(self):
        # An affine map swapping two centered pairs must be a scaling.
        for c in (I, -I):
            self.assertEqual({c, -c}, {I, -I})
            self.assertEqual({c*I, -c*I}, {1, -1})
            self.assertEqual(c**2, -1)

    def test_fricke(self):
        self.assertEqual(quotient(), 0)
        self.assertEqual(fixed_points(), {0: 1728, 8: 8000})


if __name__ == "__main__":
    unittest.main()
