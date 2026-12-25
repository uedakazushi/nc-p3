"""Graph of a Brauer character in the Mukai lattice, omitting unimodular summands."""

from itertools import combinations, product
from math import gcd

import sympy as sp

G = sp.zeros(6)
G[0, 5] = G[5, 0] = -1
G[1, 2] = G[2, 1] = 1
G[3, 4] = G[4, 3] = 1


def char_basis(a, b):
    if (a, b) == (1, 1):
        return [(1, 1), (-1, 1)]
    if (a, b) == (1, 0):
        return [(0, 1), (-2, 0)]
    return [(1, 0), (0, 1+b)]


def graph(a, b):
    return sp.Matrix([[0, x, x, y, y, -sp.Rational(a*x+b*y, 2)]
                      for x, y in char_basis(a, b)]).T


def algebraic(a, b):
    n = 2 if a or b else 1
    return sp.Matrix([[n, -a, 0, -b, 0, 0], [0, 1, -1, 0, 0, 0],
                      [0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 0, 1]]).T


def index(M):
    """Index in the saturation of the column span."""
    return gcd(*(int(M[list(idx), :].det()) for idx in combinations(range(M.rows), M.cols)))


def gram(M):
    return M.T*G*M


def exponential(x, y, u, v):
    D = sp.Matrix([x, y, u, v])
    E = sp.eye(6)
    E[1:5, 0] = D
    E[5, 1:5] = D.T*G[1:5, 1:5]
    E[5, 0] = x*y+u*v
    return E


if __name__ == "__main__":
    for a, b in product(range(2), repeat=2):
        T, N = graph(a, b), algebraic(a, b)
        assert T.T*G*N == sp.zeros(2, 4)
        assert index(T) == index(N) == 1
        print((a, b), tuple(gram(T).diagonal()), gram(N).det())
