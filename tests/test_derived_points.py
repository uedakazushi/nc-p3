import sys
import unittest
from pathlib import Path

from sympy import Rational

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from verify_derived_points import (  # noqa: E402
    INDICES, PAIRS, extensions, graph_sample, lattice, move, normal_pair, pairing,
)


class TestDerivedPoints(unittest.TestCase):
    def test_lattice(self):
        x, twist, E = lattice()
        for a, c, m in [(1, -2, 7), (2, 5, -3)]:
            f = (-1)**a * x**c * twist**m
            self.assertEqual(f.T * E * f, E)

    def test_inverse_serre(self):
        p = (1, 1, 0, 0)
        self.assertEqual(move(p), (1, Rational(308, 15), 0, 0))
        self.assertEqual(move(p, -1), (1, Rational(15, 308), 0, 0))
        for p in graph_sample():
            self.assertEqual(move(move(p), -1), p)

    def test_normal_directions(self):
        for i, j in PAIRS:
            p = tuple(int(v in (i, j)) for v in INDICES)
            q, r = [normal_pair(i, j, k) for k in INDICES if k not in (i, j)]
            self.assertEqual(q[j] * r[j], move(p, -1)[j])
            self.assertEqual((pairing(p, q), extensions(p, q)), (1, 1))
            self.assertEqual(extensions(q, move(p, -1)), 1)

    def test_point_tangents(self):
        for p in graph_sample()[:10]:
            tangent = 3 if sum(map(bool, p)) == 1 else 1
            self.assertEqual(extensions(p, p), tangent)
            self.assertEqual(3 - pairing(p, p), tangent)


if __name__ == "__main__":
    unittest.main()
