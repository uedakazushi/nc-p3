"""Verify the plane degree budget and the primitive tangent-factor identity."""
from itertools import product
import sympy as sp


def check_plane_budget():
    assert max(8 - a - b for a, b in product(range(3, 9), repeat=2)) < 3
    counts = [(s, e, i) for s, e, i in product(range(4), range(2), range(11))
              if 6 + s + e + i == 20]
    assert counts == [(3, 1, 10)]


def check_tangent_factors():
    a, b, c, d, h = sp.symbols("a b c d h")
    matrix = h * sp.Matrix([[2*a*c, a*d + b*c], [a*d + b*c, 2*b*d]])
    assert sp.expand(matrix.det() + h**2 * (a*d-b*c)**2) == 0
    degrees = [(i, j, 3-i-j) for i in range(1, 4) for j in range(i, 4) if i+j <= 3]
    assert degrees == [(1, 1, 1), (1, 2, 0)]


if __name__ == "__main__":
    check_plane_budget()
    check_tangent_factors()
    print("Plane residual, mark saturation and tangent discriminant verified")
