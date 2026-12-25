"""Two incidence fibrations and the primitive degree of the genus-one fiber."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from reflection_fivefold import incidence, intersections, points, symplectic, verify


class FivefoldTests(unittest.TestCase):
    def test_q4(self):
        for p in [3, 5]:
            pts, lines, _ = verify(p)
            self.assertEqual(pts, (p+1)*(p*p+1))
            self.assertEqual(lines, (p*p+1)*(p*p+p+1))

    def test_smooth_cut(self):
        flags, cut = incidence(3)
        self.assertEqual(len(cut), 40)
        self.assertEqual(len({frozenset(x & cut) for x in flags.values()}), 40)

    def test_common_point(self):
        flags, cut = incidence(3)
        for point, family in flags.items():
            self.assertEqual(frozenset.intersection(*(family & cut)), {point})

    def test_polarity(self):
        pts = points(3)
        for v in pts:
            self.assertEqual(sum(symplectic(v, w, 3) == 0 for w in pts), 13)

    def test_quadratic(self):
        for dim in [4, 5]:
            values = intersections(2, dim)
            self.assertEqual(values[1]//2, 4)
            self.assertEqual(values[3], 1)

    def test_section(self):
        for d in range(1, 5):
            self.assertEqual(intersections(d, 4), intersections(d, 5)[:-1])


if __name__ == '__main__':
    unittest.main()
