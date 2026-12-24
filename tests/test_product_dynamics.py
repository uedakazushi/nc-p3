import sys
import unittest
from pathlib import Path

import sympy as sp
from flint import fmpz_poly

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from product_dynamics import (  # noqa: E402
    FIRST, SECOND, U, chord, discriminant, interpolate, period_two, plane_rank,
    quintic, separate,
)


class TestProductDynamics(unittest.TestCase):
    def test_plane_curve(self):
        x, y = sp.symbols("x y")
        f = quintic()
        self.assertEqual(plane_rank(f), (66, 66))
        sub = dict(zip(U, (x*y, -x-y, 1), strict=True))
        diff = (chord(FIRST, x, y)*chord(SECOND, y, x)
                - chord(SECOND, x, y)*chord(FIRST, y, x))
        self.assertEqual(sp.expand(diff-(y-x)*f.as_expr().subs(sub)), 0)

    def test_homothety(self):
        x, y = sp.symbols("x y")
        add = sp.Matrix([[3, -2, 1, 0, 0], [0, 3, -2, 1, 0], [0, 0, 3, -2, 1]])
        self.assertEqual(chord(FIRST+add, x, y), chord(FIRST, x, y))
        self.assertEqual(quintic(FIRST+add, SECOND), quintic())

    def test_interpolation(self):
        self.assertEqual(interpolate([7, 10, 17]), fmpz_poly([7, 1, 2]))
        with self.assertRaises(ValueError):
            interpolate([0, 0, 1])

    def test_separation(self):
        self.assertEqual(separate(), (190, [(1, 10), (2, 30), (12, 10)]))

    def test_ends(self):
        for p in (period_two(FIRST), period_two(SECOND)):
            self.assertEqual((p.degree(), p.gcd(p.derivative()).degree()), (20, 0))

    def test_outside_interpolation(self):
        disc = discriminant()
        for v in (-1, 197):
            self.assertEqual(disc(v), period_two(FIRST+v*SECOND).discriminant())


if __name__ == "__main__":
    unittest.main()
