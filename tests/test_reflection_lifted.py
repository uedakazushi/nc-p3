import sys
from pathlib import Path
from math import gcd
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_lifted import twists


class Lifted(unittest.TestCase):
    def test_reflections(self):
        for m in range(3, 33):
            for c in range(2):
                actual, predicted = twists(m, c)
                self.assertEqual(actual, predicted)
                d = m//gcd(2, m)
                self.assertEqual(len(actual), gcd(4, m)*gcd(2, d))

    def test_order_three(self):
        self.assertEqual(twists(3)[0], {((0, 0), (0, 0))})

    def test_order_eight(self):
        ans, _ = twists(8)
        self.assertEqual({a for a, _ in ans}, {(0, 0), (2, 0), (4, 0), (6, 0)})
        self.assertEqual({b for _, b in ans}, {(0, 0), (4, 0)})


if __name__ == "__main__":
    unittest.main()
