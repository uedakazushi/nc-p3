"""Comparison at the exceptional plane and the involution criterion."""
from itertools import combinations, permutations

from sympy import Matrix, cancel, diff, expand, prod, symbols

a, b, c, X, Y = symbols("a b c X Y")
points = (a, b, c, -a-b-c)


def signed_action(perm):
    p = Matrix.eye(4)[list(perm), :]
    return p.det()*p


def frame_action(perm):
    """Three pair partitions, with 0 in the first pair."""
    rows = []
    for i in range(1, 4):
        pair = {perm[0], perm[i]}
        if 0 not in pair:
            pair = set(range(4))-pair
        rows.append(max(pair)-1)
    return tuple(rows)


def square(seq):
    return tuple(expand((seq[0]+seq[i])**2) for i in range(1, 4))


def equivariant(perm):
    s = square(signed_action(perm)*Matrix(points))
    return tuple(square(points)[i] for i in frame_action(perm)) == s


def vandermonde(seq):
    return prod(i-j for i, j in combinations(seq, 2))


def ratio():
    return cancel(vandermonde(square(points))/vandermonde(points))


def quad(u, v, w):
    return u*Y*(Y-X)+v*X*(X-Y)+w*X*Y


def difference(u, v, w):
    f = quad(u, v, w)
    return expand(f-f.subs({X:Y, Y:X}, simultaneous=True))


if __name__ == "__main__":
    print("All signed permutations", sum(equivariant(p) for p in permutations(range(4))))
    print("Discriminant ratio before squaring", ratio())
    print("Symmetry difference", difference(a, b, c).factor())
