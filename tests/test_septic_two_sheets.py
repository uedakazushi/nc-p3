from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_sheets import exchange, hyperelliptic, theta_action


class SepticSheets(unittest.TestCase):
    def test_exchange(self):
        self.assertEqual([exchange(b) for b in (2, -2)], [20, 20])

    def test_theta(self):
        for s in (1, -1):
            v = sp.Matrix([1, s*sp.I])
            self.assertEqual(theta_action()*v, s*v)

    def test_hyperelliptic(self):
        self.assertEqual(hyperelliptic(), sp.Symbol("b")**2)


if __name__ == "__main__":
    unittest.main()
