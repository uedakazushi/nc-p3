import sys
import unittest
from pathlib import Path

from sympy import Matrix, Rational

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from klein_geiser import bitangents, conjugation, group, klein, orbits  # noqa: E402
from plane_geiser import X, dual, from_net  # noqa: E402
from verify_point_completion import cubic_change, graded_dimensions, plane, ribbon  # noqa: E402


class PointCompletionTest(unittest.TestCase):
    def test_associated_graded(self):
        for sign in (1, -1):
            self.assertEqual(graded_dimensions(5, sign), (1, 3, 6, 10, 15))

    def test_cubic_quotient(self):
        self.assertEqual(cubic_change(1), (0, 1))
        self.assertEqual(cubic_change(-1), (12, 12))

    def test_plane(self):
        net, quartic = plane()
        self.assertEqual(quartic, klein(*dual))
        x, y, z = X
        self.assertEqual(from_net(net).cross(Matrix([y**2, z**2, x**2])), Matrix.zeros(3, 1))

    def test_ribbon_frame(self):
        changed = Matrix([[1, 7, 0], [-5, 6, 0], [3, 1, -5]])
        for c in (3, -1):
            for d in (-3, 0, 1, 3):
                self.assertEqual(ribbon(c, 3, d, changed), (c, Rational(d, 3)))
                if d:
                    self.assertEqual(ribbon(Rational(1, c), d, 3),
                                     (Rational(1, c), Rational(3, d)))

    def test_klein_action(self):
        generators = bitangents(29, 16)
        self.assertEqual(generators, bitangents(43, 4))
        self.assertEqual(len(group(generators)), 168)
        rows = orbits(generators)
        self.assertEqual([r[1] for r in rows], [8, 168, 56, 56])
        self.assertEqual(conjugation(generators, rows), [0, 1, 3, 2])


if __name__ == "__main__":
    unittest.main()
