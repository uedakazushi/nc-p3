"""The rank-one conic in the tangent space of a genus-two branch locus."""
from math import prod
import sympy as sp


def matrices(points):
    """Residue pairing with monomials of degree at most n-4."""
    vectors = []
    for x in points:
        fp = prod(x-y for y in points if y != x)
        vectors.append([sp.Rational(x**i, fp) for i in range(len(points)-3)])
    pairing = sp.Matrix(vectors).T
    pgl = sp.Matrix([[1, x, x*x] for x in points])
    return pairing, pgl


def verify():
    t, z = sp.symbols("t z")
    dp = sp.Matrix([[-t, 1, 0], [0, -t, 1]])
    conic = sp.Matrix([1, z, z*z])
    assert dp*conic == ((z-t)*sp.Matrix([1, z])).expand()
    assert dp*conic.diff(z).subs(z, t) == sp.Matrix([1, t])
    five = [0, 3, 5, 17, 19]
    p, m = matrices(five+[11])
    q, n = matrices(five)
    assert p*m == sp.zeros(3, 3) and q*n == sp.zeros(2, 3)
    assert dp.subs(t, 11)*p == q.row_join(sp.zeros(2, 1))
    return p.rank(), q.rank(), list(dp*conic.diff(z).subs(z, t))


if __name__ == "__main__":
    print("cotangent dimensions and projected conic tangent", verify())
