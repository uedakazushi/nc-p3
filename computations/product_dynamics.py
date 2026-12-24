"""Two degree-five maps on the common genus eleven divisor.

All univariate discriminants are computed in Z[x], with interpolation over Q.
The plane quintic is checked independently from the multiplication map.
"""
from math import comb

import sympy as sp
from flint import fmpq_poly, fmpz_poly, nmod_mat

FIRST = sp.Matrix([[2, -1, -1, 2, 3], [1, 3, -2, -1, 2], [-1, 2, -1, 3, 1]])
SECOND = sp.Matrix([[-1, 2, 1, 3, -1], [3, -2, 3, -2, 1], [1, 2, -2, 0, 2]])
U = sp.symbols("u:3")


def chord(matrix, x, y):
    """Det([1,x,x^2], p(x), [1,y,y^2]) divided by y-x."""
    a, b, c = matrix*sp.Matrix([x**j for j in range(5)])
    return sp.expand((b-x*a)*y-(c-x*b))


def quintic(first=FIRST, second=SECOND):
    columns = [list(U)+[0, 0], [0]+list(U)+[0], [0, 0]+list(U)]
    columns += [list(m.T*sp.Matrix(U)) for m in (first, second)]
    return sp.Poly(sp.Matrix(columns).det(method="domain-ge"), *U, domain=sp.ZZ)


def plane_rank(curve, p=1009):
    if not sp.isprime(p) or not curve.is_homogeneous or curve.total_degree() != 5:
        raise ValueError("use a prime and a homogeneous quintic")

    def triples(d):
        return [(i, j, d-i-j) for i in range(d+1) for j in range(d+1-i)]

    pos = {q: i for i, q in enumerate(triples(10))}
    rows = []
    for v in U:
        for m in triples(6):
            row = [0]*len(pos)
            for u, c in curve.diff(v).terms():
                row[pos[tuple(i+j for i, j in zip(m, u, strict=True))]] = int(c)
            rows.append(row)
    return nmod_mat(rows, p).rank(), comb(12, 2)


def degree_five(matrix):
    a, b, c = (fmpz_poly(list(map(int, matrix.row(i)))) for i in range(3))
    x = fmpz_poly([0, 1])
    return c-x*b, b-x*a


def period_two(matrix):
    n, d = degree_five(matrix)
    x = fmpz_poly([0, 1])
    f, g = [sum(q[j]*n**j*d**(5-j) for j in range(6)) for q in (n, d)]
    fixed = n-x*d
    if not fixed:
        raise ValueError("identically fixed")
    h, r = divmod(f-x*g, fixed)
    if r != 0:
        raise ArithmeticError("nonzero remainder")
    return h


def interpolate(values):
    """Newton interpolation at consecutive integers starting at zero."""
    acc = fmpq_poly()
    basis = fmpq_poly([1])
    row = list(values)
    for j in range(len(row)):
        acc += basis*row[0]
        row = [b-a for a, b in zip(row, row[1:])]
        basis = basis*fmpq_poly([-j, 1])/(j+1)
    if any(c.denominator != 1 for c in acc.coeffs()):
        raise ValueError("polynomial does not have integral coefficients")
    return fmpz_poly([int(c) for c in acc.coeffs()])


def discriminant():
    values = []
    for t in range(191):
        h = period_two(FIRST+t*SECOND)
        if h.degree() != 20:
            raise ArithmeticError("a root is at infinity")
        values.append(h.discriminant())
    return interpolate(values)


def separate():
    """Compare the two outer squarefree parts with independent resultants."""
    disc = discriminant()
    parts = {int(e): f for f, e in disc.factor_squarefree()[1]}
    x, y, t = sp.symbols("x y t")
    b = chord(FIRST+t*SECOND, x, y)
    d = b.diff(y)
    n = -b.subs(y, 0)
    fixed = n-x*d
    minus = n.diff(x)-x*d.diff(x)+d
    res = sp.Poly(sp.resultant(n, d, x), t)
    # Remove the extraneous common leading coefficient at a fixed infinity.
    mult = sp.Poly(sp.resultant(fixed, minus, x), t).exquo(
        sp.Poly(sp.Poly(d, x).LC(), t))

    def monic(f):
        return sp.Poly.from_list([int(c) for c in f.coeffs()[::-1]], t).monic()

    if res.monic() != monic(parts[12]) or mult.monic() != monic(parts[1]):
        raise ArithmeticError("the two resultant tests do not agree")
    return disc.degree(), sorted((e, f.degree()) for e, f in parts.items())


if __name__ == "__main__":
    print("quintic", plane_rank(quintic()))
    print("periods", [(p.degree(), p.gcd(p.derivative()).degree())
                      for p in (period_two(FIRST), period_two(SECOND))])
    print("discriminant", separate())
