from pathlib import Path
import sys
import unittest

from sympy import Matrix, Symbol, expand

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

    def test_tilt(self):
        self.assertEqual(tilt()**(-3) * Matrix([4, -4]), Matrix([4, 20]))


if __name__ == "__main__":
    unittest.main()
