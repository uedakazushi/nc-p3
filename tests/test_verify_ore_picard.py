"""Regression tests for the degree-six Frobenius polynomial on the K3 family."""
import unittest

from computations.verify_ore_picard import MODULI, certificate, field_tables


class OrePicard(unittest.TestCase):
    def test_fields(self):
        for modulus in MODULI:
            add, mul = field_tables(modulus)
            for x in range(len(add)):
                y = x
                for _ in range(len(modulus)):
                    y = mul[mul[mul[y][y]][mul[y][y]]][y]
                self.assertEqual(y, x)
                self.assertEqual(add[x][mul[4][x]], 0)

    def test_counts_and_frobenius(self):
        data, traces, coeff = certificate()
        self.assertEqual(data, [
            ((6, 11, 8), (0, 0, 2)),
            ((292, 67, 266), (2, 2, 2)),
            ((7818, 371, 7436), (0, 0, 2)),
        ])
        self.assertEqual(traces, (2, -26, -382))
        self.assertEqual(coeff, [1, -2, 15, 100, 375, -1250, 15625])


if __name__ == "__main__":
    unittest.main()
