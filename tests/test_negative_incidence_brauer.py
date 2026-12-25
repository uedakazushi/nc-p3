import unittest

import sympy as sp

from computations import negative_incidence_brauer as br


class IncidenceBrauer(unittest.TestCase):
    def test_descent(self):
        for diff in br.identities():
            self.assertEqual(sp.expand(diff), sp.zeros(3))
        self.assertEqual(abs((-2*br.R).det()), 4)
        self.assertEqual((sp.eye(2)-br.R).det(), 2)

    def test_rotations(self):
        rotations = list(br.rotations())
        self.assertEqual(len(rotations), 4)
        for n in range(4):
            self.assertIn(br.R**n, rotations)
        self.assertEqual(br.orbit((1, 1)), {(1, 1)})
        self.assertEqual(br.orbit((1, 0)), {(1, 0), (0, 1)})

    def test_index(self):
        for v in br.characters():
            K = br.kernel(v)
            self.assertEqual((sp.Matrix([v])*K) % 2, sp.zeros(1, 2))
            self.assertEqual(K.det(), 2 if any(v) else 1)

    def test_hodge_lattices(self):
        self.assertEqual(br.gram((0, 0)), 2*sp.eye(2))
        self.assertEqual(br.gram((1, 1)), 4*sp.eye(2))
        for v in [(1, 0), (0, 1)]:
            self.assertEqual(br.gram(v), sp.diag(2, 8))
