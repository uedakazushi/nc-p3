from itertools import combinations, product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_six_marks import SixMarks


class Marks(unittest.TestCase):
    def test_d6(self):
        for order in range(2, 15):
            m = SixMarks(order)
            for g, h in product(m.kernels, m.halves):
                if g is None:
                    d, u = m.two[1:], (0, 0)
                else:
                    d, u = [g, m.add(g, g), m.add(g, g, g)], g
                first = [m.add(v, m.neg(u)) for v in d]
                last = [m.add(v, u, m.neg(h)) for v in d]
                self.assertEqual(sorted(first+last), sorted(m.marks(g, h)))
                for triple in (first, last):
                    for i, j in combinations(range(3), 2):
                        self.assertEqual(m.add(triple[i], m.neg(triple[j])),
                                         m.add(d[i], m.neg(d[j])))
                        self.assertEqual(m.add(triple[i], triple[j]), m.neg(d[3-i-j]))
                for i, j in product(range(3), repeat=2):
                    self.assertEqual(m.add(first[i], last[j]),
                                     m.add(d[i], d[j], m.neg(h)))

    def test_removed_values(self):
        for order in [2, 4]:
            m = SixMarks(order)
            eta = m.step, 0
            for g in m.kernels:
                group = m.two if g is None else [
                    (g[0]*i % m.n, g[1]*i % m.n) for i in range(4)]
                if eta not in group:
                    continue
                removed = set(map(m.mod, group))
                for h in m.halves:
                    marks = [v for v in m.marks(g, h) if v in m.torsion]
                    good = any(m.add(v, w) not in removed
                               for v, w in combinations(marks, 2))
                    self.assertEqual(not good, order == 2 and g is not None
                                     and m.mod(g) == m.mod(h))

    def test_lists_before_identifications(self):
        for n in range(2, 21):
            groups = SixMarks(n).groups()
            expected = [2, 2, 4, 4, 16] if n % 2 == 0 else [1]*4 + [2]*6 + [4]*3
            self.assertEqual(sorted(map(len, groups.values())), expected)


if __name__ == "__main__":
    unittest.main()
