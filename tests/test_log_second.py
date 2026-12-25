import sys
from itertools import permutations
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from log_second import M, P, anchor, cancel, coords, h, inverse, orders, r


class SecondQuotient(unittest.TestCase):
    def test_relations(self):
        for i, j, k, m in permutations(range(4)):
            a, b, c = coords(i, k, m)
            self.assertEqual(cancel(b*P*M[j]**2/c**2), 1)
            self.assertEqual(cancel(b**2*r[j]**2/(a*P**2*r[j]**2)), 1)
            self.assertEqual(cancel(anchor(i)*M[i]), r[i])

    def test_charts(self):
        self.assertEqual(inverse(), h)
        for u in [0, 1, -1, 5]:
            self.assertEqual(inverse().subs(h, u), u)

    def test_over_origin(self):
        for k in [1, 2, 3, 4, 11]:
            a, b, c = orders([1, 1, 1, k])
            groups = [min(a), min(b), min(c)]
            visible = {i for i, v in enumerate(groups) if v == min(groups)}
            self.assertEqual(visible, {1, 2} if k == 1 else {1} if k == 2
                             else {0, 1} if k == 3 else {0})


if __name__ == "__main__":
    unittest.main()
