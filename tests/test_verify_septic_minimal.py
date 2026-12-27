"""The order-four graph, norm bounds, and four distinct actions on elliptic lines."""
import unittest

from sympy import Matrix, diag

from computations.verify_septic_minimal import actions, graph, minimal


class TestMinimalElliptic(unittest.TestCase):
    def test_graph(self):
        index, form, coords, delta = graph()
        self.assertEqual(abs(index), 16)
        J = Matrix([[0, 4], [-4, 0]])
        self.assertEqual(form, diag(J, J))
        self.assertTrue(all(x.is_integer for x in coords))
        self.assertTrue(all(x % 4 == 0 for x in delta))

    def test_norms(self):
        inv, ordinary, ramified = minimal()
        self.assertEqual(tuple(11*x for x in inv), (8, 4, 4, 2))
        self.assertEqual(ordinary, {((1, 0, 0, 0), 4), ((1, -1, 1, 0), 4)})
        self.assertEqual(ramified, {((0, 1, -1, 0), 4), ((2, -1, 1, 0), 4)})

    def test_directions(self):
        swaps, rank = actions()
        self.assertEqual(swaps, [[()]*4, [()]*4,
                                 [(2,), (3,), (0,), (1,)],
                                 [(3,), (2,), (1,), (0,)]])
        self.assertEqual(rank, 4)
