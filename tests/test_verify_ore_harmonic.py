"""Harmonic K3 trace and pencil certificates."""
import unittest

from computations.verify_ore_harmonic import frobenius, projections


class HarmonicK3(unittest.TestCase):
    def test_point_counts(self):
        data, coeffs = frobenius()
        self.assertEqual(data, [(68, 31, 70), (14276, 499, 13786),
                                (2411864, 6583, 2408362)])
        self.assertEqual(coeffs, [1, -2, 247, 676, 41743, -57122, 4826809])

    def test_pencil_orbits(self):
        t = projections()
        self.assertEqual(len(set(t.values())), 11)
        for i in range(2, 6):
            self.assertEqual(t[0, i], t[1, i])
        self.assertEqual(sum(len(set(v)) == 2 for v in t.values()), 6)


if __name__ == "__main__":
    unittest.main()
