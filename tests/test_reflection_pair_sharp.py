from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_pair_sharp import graph_check, kernel_check, order_four


class PairSharp(unittest.TestCase):
    def test_biquadratic(self):
        self.assertTrue(graph_check().is_polynomial())

    def test_order_four(self):
        a = order_four()
        for value in (-1, 1):
            self.assertFalse((a**2-value).equals(0))

    def test_kernel(self):
        for m in range(2, 101):
            self.assertEqual(kernel_check(m), 2 if m == 2 or m % 2 else 4)


if __name__ == "__main__":
    unittest.main()
