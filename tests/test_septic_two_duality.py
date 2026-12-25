from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_duality import addition, multiplicities, residues


class SepticDuality(unittest.TestCase):
    def test_residues(self):
        roots = sp.symbols("a:4", nonzero=True)
        self.assertEqual(residues(), (4*sp.Symbol("e")**2/sp.prod(roots), 4))

    def test_addition(self):
        self.assertEqual(addition(), 0)

    def test_coincidences(self):
        self.assertEqual(multiplicities((1, 2, 3, 5)), [4, 4])
        self.assertEqual(multiplicities((1, 2, 3, 6)), [2, 4])
        self.assertEqual(multiplicities((1, -1, 2, -2)), [2, 2])


if __name__ == "__main__":
    unittest.main()
