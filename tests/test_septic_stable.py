"""Polars, crossing nodes, and marked orbits of a split conic."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from septic_stable import (check_nodes, conic_orbits, examples, net, orbits,
                           self_adjoint_dimension, z)


class NodalSepticTests(unittest.TestCase):
    def test_orbit_decomposition(self):
        self.assertEqual([orbits(a, b) for a, b in examples()], [
            (1, [1]*6), (2, [2]*3), (6, [6]),
            (1, [1]*4), (2, [1, 1, 2]), (2, [2]),
        ])

    def test_single_vertex(self):
        self.assertEqual(conic_orbits((-1, 1), (-2, 2)), 2)
        self.assertEqual(conic_orbits((-1, 1), (-2, 3)), 4)

    def test_actions_on_rows(self):
        for a, b in examples():
            A, B = [tuple(h*x+k for x in r[::-1]) for r, h, k in [(b, 3, -7), (a, -2, 1)]]
            self.assertEqual(orbits(A, B), orbits(a, b))

    def test_bad_rows(self):
        with self.assertRaises(ValueError):
            orbits((0, 0, 0), (0, 1, 2))
        with self.assertRaises(ValueError):
            orbits((0, 1, 2), (7, 3, -1))

    def test_nodes(self):
        self.assertEqual([check_nodes(a, b) for a, b in examples() if z not in a], [4, 4, 6, 6, 8])

    def test_common_self_adjoint_operators(self):
        for a, b in examples():
            if z not in a:
                self.assertEqual(self_adjoint_dimension(net(a, b)), 4)


if __name__ == '__main__':
    unittest.main()
