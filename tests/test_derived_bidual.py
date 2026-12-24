from pathlib import Path
import sys
import unittest

from sympy import Matrix, Symbol, expand, symbols

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from verify_derived_bidual import (  # noqa: E402
    defect, hilbert, line_ideal, self_pairing, tilt, universal_identity,
)


class TestDerivedBidual(unittest.TestCase):
    def test_rank_one(self):
        delta = universal_identity()
        self.assertEqual(delta.subs({"a": 2, "b": -1, "c": 0}), 2)
        self.assertEqual(delta.subs({"a": 3, "b": -3, "c": 1}), 0)
        with self.assertRaises(ValueError):
            defect((0, 1), (1, 1))

    def test_difference(self):
        k = Symbol("k")
        a, b, c = -2, 3, 6
        for t in (1, 2, -3):
            degrees = (a + t, b + t, c + t)
            coeff = (-3, 2, 2)
            expected = hilbert(k) - (k + 2) * defect((a, b, c), coeff)
            self.assertEqual(expand(self_pairing(degrees, coeff, k) - expected), 0)

    def test_line(self):
        self.assertEqual(line_ideal(0), (1, 4))
        self.assertEqual(line_ideal(4), (35, 12))
        self.assertEqual(line_ideal(8), (165, 20))

    def test_curve_euler(self):
        # Two arbitrary classes in (x-1)^2 modulo (x-1)^4.
        a, b, c, d, n = symbols("a b c d n")
        basis = Matrix([[1, -2, 1, 0], [0, 1, -2, 1]])
        euler = Matrix(4, 4, lambda i, j: hilbert(4*n + j - i))
        self.assertEqual(expand((Matrix([[a, b]]) * basis * euler
                                 * basis.T * Matrix([c, d]))[0]), 0)
        # A codimension-two ideal has the same sections in Euler
        # characteristic against either class as a rank-one free object.
        ideal = Matrix([[1 - a, 2*a - b, 2*b - a, -b]])
        chi = (ideal * euler * basis.T * Matrix([c, d]))[0]
        self.assertEqual(expand(chi), expand(c*(4*n + 3) + d*(4*n + 4)))

    def test_tilt(self):
        self.assertEqual(tilt()**(-3) * Matrix([4, -4]), Matrix([4, 20]))


if __name__ == "__main__":
    unittest.main()
