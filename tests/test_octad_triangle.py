"""Order-three octads, both before and after the triangular move."""
import unittest

from computations import octad_triangle as tri


class TriangularOctadTest(unittest.TestCase):
    def test_lattice(self):
        self.assertEqual(tri.numerical(), 6)

    def test_last_two_wall_cones(self):
        self.assertEqual(tri.wall_cone(6), (7, 2))
        self.assertEqual(tri.wall_cone(11), (8, 0))

    def test_oriented_move(self):
        for k, model in ((6, tri.nodal), (11, tri.fermat)):
            expected = list(tri.EXCEPTIONS)[k-1]
            original, moved = model(), model(moved=True)
            self.assertEqual(tri.walls(original), expected)
            self.assertEqual(tri.walls(moved[[0, 1, 2, 3, 6, 7, 4, 5]]), expected)
            self.assertEqual(sum(tuple(t) in set(map(tuple, original)) for t in moved), 7)

    def test_plane_maps(self):
        for moved in (True, False):
            for x in (tri.nodal(5, moved), tri.fermat(moved)):
                self.assertEqual(tri.planes(x), (3, 3))

    def test_evaluation(self):
        for moved in (True, False):
            for x in (tri.nodal(5, moved), tri.fermat(moved)):
                self.assertEqual(tri.evaluation(x), (3, 3, 2, 0))

    def test_gale_evaluation(self):
        for moved in (True, False):
            for x in (tri.nodal(5, moved), tri.fermat(moved)):
                y = tri.kernel(x.T).T[[1, 0, 3, 2, 5, 4, 7, 6]]
                self.assertEqual(tri.evaluation(y), (3, 3, 2, 0))
                self.assertEqual(tri.planes(y), (3, 3))


if __name__ == "__main__":
    unittest.main()
