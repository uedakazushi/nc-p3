from pathlib import Path
import sys
import unittest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_three_complement import duplication, duplication_check, exceptional, h, quotient


class SepticComplement(unittest.TestCase):
    def test_models(self):
        self.assertEqual(quotient(), 0)
        self.assertEqual(duplication_check(), 0)

    def test_critical_parameters(self):
        j0, j1728 = exceptional()
        self.assertEqual(sp.cancel(j0*(h-4)), sp.expand(256*(h-3)**3))
        self.assertEqual(sp.cancel(j1728*(h-4)), sp.expand(64*h*(2*h-9)**2))

    def test_original_point(self):
        self.assertEqual(sp.cancel(duplication(1, h)-(h-1)**2/(4*h)), 0)


if __name__ == "__main__":
    unittest.main()
