from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_pair_kummer import Pair, coefficient_table


class KummerPair(unittest.TestCase):
    def test_coefficients(self):
        roots, weights = coefficient_table()
        self.assertEqual((sum(roots.values()), sum(weights.values())), (126, 56))
        for (u, v, t, l), m in roots.items():
            if u == v == 0:
                self.assertEqual(m, 10 if (t, l) == (0, 1) else 8)
            elif abs(u)+abs(v) == 1:
                self.assertEqual(m, 4)
            elif abs(u) == abs(v) == 1:
                self.assertEqual(m, 2)
            else:
                self.assertEqual((t, l, m), (0, 1, 1))

    def test_profiles(self):
        for t, l in ((0, 1), (1, 0), (1, 1)):
            self.assertEqual(Pair(8, t, l).verify(), (161, 163))
        self.assertEqual(Pair(8, 1, 2).verify(), (55, 55))

    def test_collision(self):
        model = Pair(8, 0, 1)
        # e=(0,1), b=(4,0), encoded by 8*i+j.
        a = model.distributions(1, 34)
        b = model.distributions(33, 34)
        self.assertEqual(a[0], b[0])
        self.assertNotEqual(a[1], b[1])
        self.assertNotEqual(model.plane(1, 34), model.plane(33, 34))
        self.assertEqual(model.distributions(1, 32), model.distributions(33, 32))


if __name__ == "__main__":
    unittest.main()
