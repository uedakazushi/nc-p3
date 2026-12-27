"""Discriminants on three sides of a tritangent triangle, over Q[A,B,C,k]."""
from itertools import combinations

from sympy import Matrix, Poly, Rational, cancel, diff, expand, prod, symbols

A, B, C, k, t, r = symbols("A B C k t r")


def polynomial(a, b, c):
    return t**4 - a*t**3 + (k - 4)*t**2 + (4*a - b*c)*t + b**2 + c**2 - 4*k


def delta(a, b, c):
    return a**3 - 4*(k+4)*a + 8*b*c


def pencil():
    h = Rational(1, 2)
    return Matrix([[1, h*t, -h*B], [h*t, 1, -h*C], [-h*B, -h*C, t*t-A*t+k]])


def pairing():
    roots = symbols("x:4")
    q, u, _, v, w = Poly(prod(t-x for x in roots), t).all_coeffs()
    z = prod(roots[0]*roots[j]-prod(roots[i] for i in [1, 2, 3] if i != j)
             for j in [1, 2, 3])
    return expand(q*v*v - w*u*u + z)


def reciprocal():
    f = -4*pencil().det()
    transformed = cancel((1-r)**4*f.subs(t, 2*(1+r)/(1-r)))
    q, u, _, v, w = Poly(transformed, r).all_coeffs()
    return expand(q*v*v - w*u*u - 64*delta(B, A, C)*delta(C, A, B))


def centre():
    return expand(8*diff(polynomial(A, B, C), t).subs(t, A/4)+delta(A, B, C))


def sixers():
    masks = [i for i in range(32) if i.bit_count() % 2 == 1]
    ans = set()
    for i, j in combinations(range(5), 2):
        for bit in [0, 1]:
            rows = []
            for z in [0, 1]:
                row = [x for x in masks if (x >> i & 1, x >> j & 1) == (z, z ^ bit)]
                assert len(row) == 4 and all((x ^ y).bit_count() == 2
                                             for x, y in combinations(row, 2))
                rows.append(row)
            assert all(sum((x ^ y).bit_count() == 4 for y in rows[1]) == 3
                       for x in rows[0])
            ans.add(frozenset(map(frozenset, rows)))
    return len(ans)


if __name__ == "__main__":
    assert expand(4*pencil().det()+polynomial(A, B, C)) == 0
    assert pairing() == reciprocal() == centre() == 0
    assert sixers() == 20
    print("Four polynomial identities and twenty double-sixes verified.")
