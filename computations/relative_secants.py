"""Restriction of a normal direction to pairs on the elliptic quartic."""
from itertools import combinations, combinations_with_replacement

from flint import nmod_mat

P = 1009
MONOMIALS = list(combinations_with_replacement(range(4), 2))
PAIRS = list(combinations(range(10), 2))


def exterior(u, v):
    return [u[i] * v[j] - u[j] * v[i] for i, j in PAIRS]


def points():
    roots = {s*s % P: s for s in range(P)}
    for t in range(P):
        x = (-3 - 2*t*t) % P
        y = (2 + t*t) % P
        if x in roots and y in roots:
            yield [1, t, roots[x], roots[y]]


def certificate():
    # F and G have four distinct generalized eigenvalues 0,1,2,3.
    f = [int(i == j) for i, j in MONOMIALS]
    g = [i * int(i == j) for i, j in MONOMIALS]
    vectors = []
    for p in points():
        v = [p[i]*p[j] % P for i, j in MONOMIALS]
        if nmod_mat(vectors+[v], P).rank() > len(vectors):
            vectors.append(v)
        if len(vectors) == 8:
            break
    assert len(vectors) == 8
    assert (nmod_mat(vectors, P) * nmod_mat([f, g], P).transpose()).rank() == 0
    restriction = nmod_mat([exterior(u, v) for u, v in combinations(vectors, 2)], P)
    tangent = nmod_mat([exterior(r, [int(i == j) for j in range(10)])
                        for r in [f, g] for i in range(10)], P)
    assert (restriction * tangent.transpose()).rank() == 0
    return len(PAIRS), tangent.rank(), restriction.rank()


def intersections():
    def pair(a, b, c, d):
        # Classes a*H + b*lambda, c*H + d*lambda
        return 8*a*c + 4*(a*d + b*c)

    return pair(1, 0, 3, -1), pair(3, -1, 3, -1), 1 + pair(3, -1, 2, 0)//2


if __name__ == "__main__":
    print("ambient, tangent, quotient", certificate())
    print("degree, square, genus", intersections())
