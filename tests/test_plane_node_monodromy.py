from pathlib import Path
import sys
import unittest
from flint import nmod_poly

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from plane_node_monodromy import P, SAMPLES, check


class PlaneNodeMonodromy(unittest.TestCase):
    def test_fibers(self):
        self.assertEqual([check(*sample) for sample in SAMPLES], [
            ([811, 654, 150, 289, 647, 313, 1], [1, 2, 3], 1),
            ([965, 932, 234, 351, 725, 515, 1], [1, 5], 1),
            ([628, 422, 827, 936, 313, 929, 1], [1, 5], -1)])

    def test_discriminants(self):
        signs = []
        for sample in SAMPLES:
            poly, _, symbol = check(*sample)
            f = nmod_poly(poly, P)
            # (-1)^(6*5/2) is negative.
            delta = -int(f.resultant(f.derivative()))
            signs.append((pow(delta, (P-1)//2, P), symbol))
        self.assertEqual(signs, [(P-1, 1), (1, 1), (1, -1)])


if __name__ == "__main__":
    unittest.main()
