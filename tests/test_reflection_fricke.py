from math import gcd, isqrt
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_fricke import (  # noqa: E402
    diagram_actions, gram, isogeny_identities, rectangular, reduce_gram, region,
)


class TestFrickeCurves(unittest.TestCase):
    def test_boundary_and_line(self):
        self.assertEqual({n: list(region(n)) for n in range(1, 10) if list(region(n))},
                         {4: [(1, 2, 1)], 7: [(1, 1, 1)], 8: [(1, 0, 1)]})
        self.assertEqual(isogeny_identities(), (0, 0))

    def test_discriminants(self):
        for n in range(1, 301):
            for v in region(n):
                a, b, c = gram(*v)
                self.assertEqual(a*c-b*b, n)
                d, e, f = reduce_gram(a, b, c)
                self.assertEqual(d*f-e*e, n)
                self.assertTrue(0 <= 2*e <= d <= f)
                self.assertEqual(reduce_gram(c, b+3*c, a+6*b+9*c), (d, e, f))

    def test_rectangular(self):
        for m in [*range(3, 240, 2), 315, 1155, 15015]:
            self.assertEqual(rectangular(m), [(m//b, 0, b) for b in range(1, isqrt(m)+1)
                                              if m % b == 0 and gcd(m//b, b) == 1])

    def test_diagrams(self):
        self.assertEqual(sorted(diagram_actions((18, 2), (6, 0), 3)), [1, 2])
        self.assertEqual(sorted(diagram_actions((10, 10), (2, 4), 5)), [1, 2, 3, 4])


if __name__ == "__main__":
    unittest.main()
