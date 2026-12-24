"""Euler polynomials, line and point ideals and the reflection tilt."""

from itertools import product

from sympy import Matrix, Symbol, expand, symbols


def hilbert(t):
    return (t + 1) * (t + 2) * (t + 3) / 6


def self_pairing(degrees, coefficients, k):
    return expand(sum(
        x * y * hilbert(k + b - a)
        for a, x in zip(degrees, coefficients)
        for b, y in zip(degrees, coefficients)
    ))


def defect(degrees, coefficients):
    moments = [sum(x * a**i for a, x in zip(degrees, coefficients)) for i in range(3)]
    if moments[0] != 1:
        raise ValueError("rank one required")
    return expand(moments[1]**2 - moments[2])


def universal_identity():
    # An arbitrary rank-one class in the four-term integral basis.
    a, b, c, k = symbols("a b c k")
    degrees = (0, -1, -2, -3)
    coeff = (1 - a - b - c, a, b, c)
    delta = defect(degrees, coeff)
    polynomial = self_pairing(degrees, coeff, k)
    assert expand(polynomial - hilbert(k) + (k + 2) * delta) == 0
    change = Matrix([[hilbert(Symbol("x") - i).expand().coeff(Symbol("x"), j)
                      for i in range(4)] for j in range(4)])
    assert change.det() != 0
    return delta


def line_ideal(k):
    """Cokernel of (f,g) -> y f - x g on the two-generator ideal (x,y)."""
    if k < 0:
        raise ValueError("nonnegative twists only")
    # A single nonzero coefficient per column permits direct row counting.
    source = [(a, b, c, k + 1 - a - b - c)
              for a, b, c in product(range(k + 2), repeat=3)
              if a + b > 0 and a + b + c <= k + 1]
    rows = {(a + t, b + 1 - t, c, d) for a, b, c, d in source for t in range(2)}
    target = sum(1 for a, b, c in product(range(k + 3), repeat=3)
                 if a + b > 0 and a + b + c <= k + 2)
    return 2 * len(source) - len(rows), target - len(rows)


def tilt():
    # (s,d) -> (a,d) where a=s+2d. F=Phi o (- tensor L).
    Phi = Matrix([[-1, 4], [0, -1]])
    twist = Matrix([[1, 0], [1, 1]])
    to_hilbert = Matrix([[1, 2], [0, 1]])
    step = to_hilbert * Phi * twist * to_hilbert.inv()
    assert step == Matrix([[1, 0], [-1, 1]])
    r, d, m = symbols("r d m")
    assert expand((2 * r + 1) * d + r * (-2 * d)) == d
    assert step**2 == Matrix([[1, 0], [-2, 1]])
    assert expand((Matrix([[1, 0], [-2 * m, 1]]) * Matrix([0, d]))[1]) == d
    return step**2


if __name__ == "__main__":
    print("rank-one defect:", universal_identity())
    print("two positions:", tilt())
    k = Symbol("k")
    for degrees, coeff in [((-1, -2), (2, -1)), ((-1, -2, -3), (3, -3, 1))]:
        print("defect, Euler correction:", defect(degrees, coeff),
              expand(hilbert(k) - self_pairing(degrees, coeff, k)))
    for n in range(13):
        assert line_ideal(n) == ((n + 1) * (n + 2) * (n + 3) // 6, 2 * n + 4)
    print("line ideal: all monomial ranks for twists 0 to 12")
