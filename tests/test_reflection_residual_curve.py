import sys
from pathlib import Path
import unittest
from math import prod

from sympy import Poly

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_residual_curve import branch, branch_locus, checks, d


class Difference(unittest.TestCase):
    def test_branch(self):
        self.assertEqual(Poly(branch_locus(), d).sqf_part().monic(),
                         Poly(d*(d*d-1)*(d*d-4), d).monic())
        self.assertEqual(list(checks()), [(True, True), (True, True)])
        for c in [3, 5, 7, 11, -3]:
            x, y = (v.subs(d, c) for v in branch)
            self.assertEqual(len({0, 1, c*c, x, y}), 5)

    def test_character_dimensions(self):
        # Fixed vectors in H^0(K) on the degree two and four quotients.
        genus_z = 1+(-8+8*2)//2
        genus_y = 1+(-4+8)//2
        small = 1+(2*genus_y-2-4)//4
        self.assertEqual((genus_z, genus_y, small), (5, 3, 1))
        self.assertEqual(genus_z, 2+3*small)
        self.assertEqual(prod([2, 2, 4, 4, 4]), 256)


if __name__ == "__main__":
    unittest.main()
