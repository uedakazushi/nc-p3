"""The two-pair move, collision and an independent projection test."""
from math import prod
import unittest

import numpy as np

from computations.octad_coupled import P, kernel
from computations.octad_double import CERTIFICATES, certify, numerical


def nodal(point, polar):
    return [(point**4 + polar) % P, point, point**2 % P, point**3 % P]


def plane_evaluation(x, y):
    w = x @ kernel(x[:2]).T % P
    rel = np.array([np.kron(w[i], y[i]) for i in range(2, 8)])
    rel = np.vstack([rel, np.kron(np.eye(2, dtype=int), y[2:4])])
    syzygy = kernel(rel)
    other = np.array([np.kron(v, u) for u, v in zip(x, y)])
    rel = np.vstack([np.kron(rel, np.eye(4, dtype=int)),
                     np.kron(np.eye(2, dtype=int), other)])
    return len(syzygy), len(kernel(rel))


class OctadDoubleTest(unittest.TestCase):
    def test_two_root_identity(self):
        self.assertEqual(numerical(), 1)

    def test_positive_weight_counts(self):
        self.assertEqual([certify(i)[2:] for i in CERTIFICATES],
                         [(715, 12), (23, 3), (36, 3), (220, 8), (6, 2),
                          (220, 8), (6, 2), (8, 2), (1, 1)])

    def test_only_two_candidates(self):
        self.assertEqual(set(range(1, 12))-set(CERTIFICATES), {6, 11})

    def test_repeated_projection(self):
        points = [2, 3, 5, 7, 11, 13, 17, 19]
        polar = prod(points[:4]) % P
        dual = prod(points[4:]) % P
        x = np.array([nodal(t, polar) for t in points])
        y = np.array([nodal(t, dual) for t in points])
        self.assertEqual(len(kernel(x[:4])), 1)
        self.assertEqual(len(kernel(y[4:])), 1)
        self.assertEqual(plane_evaluation(x, y), (1, 0))
        swapped = [2, 3, 0, 1, 4, 5, 6, 7]
        self.assertEqual(plane_evaluation(y[swapped], x[swapped]), (1, 0))

    def test_plane_conic(self):
        pts = [2, 3, 5, 11, 17]
        pts.append(13**2 * pow(prod(pts), -1, P) % P)
        pts += [1, 7]
        self.assertEqual(len(set(pts)), 8)
        self.assertEqual(prod(pts)*pow(13**2, -1, P) % P, 7)
        x = np.array([[(t**3-13) % P, t, t**2 % P] for t in pts])
        monomials = np.array([[a*a, a*b, a*c, b*b, b*c, c*c] for a, b, c in x])
        conic = kernel(monomials[:6])
        self.assertEqual(len(conic), 1)
        self.assertTrue((monomials[6:] @ conic.T % P).all())


if __name__ == "__main__":
    unittest.main()
