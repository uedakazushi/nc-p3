import unittest

from sympy import expand

from computations import negative_stable_grid as grid


class StableGridTest(unittest.TestCase):
    def test_family(self):
        self.assertEqual([expand(x) for x in grid.equations()], [0]*6)

    def test_diagonal(self):
        f = grid.quad(grid.a, grid.b)
        for name in (grid.u, grid.s/grid.u):
            value = f.xreplace({grid.A: name**2, grid.B: grid.s,
                                grid.U: name, grid.V: name})
            x = grid.u+grid.s/grid.u
            self.assertEqual(expand(value/name**2-(x-grid.a)*(x-grid.b)), 0)

    def test_crossings(self):
        counts = grid.verify()
        self.assertEqual([counts[i, False] for i in range(4)], [1, 14, 39, 12])
        self.assertEqual([counts[i, True] for i in range(4)], [0, 1, 6, 3])

    def test_weights(self):
        self.assertEqual(list(grid.line_weights(
            ((0, 3), (1, 5), (2, 4)))), [(2, 0), (0, 2), (1, 1)])
        self.assertEqual(list(grid.line_weights(
            ((0, 1), (2, 3), (4, 5)))), [(0, 0), (2, 0), (0, 2)])
        self.assertEqual(list(grid.line_weights(
            ((0, 1), (2, 4), (3, 5)))), [(0, 0), (1, 1), (1, 1)])

    def test_no_triple(self):
        blocks = ((0, 2, 4), (1,), (3,), (5,))
        self.assertGreater(2+sum(next(grid.line_weights(blocks))), 4)
