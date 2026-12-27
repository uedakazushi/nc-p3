"""Integral checks for the upper bound on marked real multiplication per genus-two curve."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product

from sympy import Matrix, eye


EDGES = tuple(combinations(range(4), 2))


def determinant(a, b, c, d, e, f):
    return (256 - 16*sum(x*x for x in (a, b, c, d, e, f))
            + 8*(a*b*d+a*c*e+b*c*f+d*e*f)
            + (a*f)**2+(b*e)**2+(c*d)**2-2*(a*b*e*f+a*c*d*f+b*c*d*e))


def matrix(row):
    result = 4*eye(4)
    for (i, j), v in zip(EDGES, row):
        result[i, j] = result[j, i] = v
    return result


def representative(row):
    g = matrix(row).tolist()
    return max(tuple(s[i]*s[j]*g[p[i]][p[j]] for i, j in EDGES)
               for p in permutations(range(4))
               for s in product((-1, 1), repeat=4) if s[0] == 1)


def configurations():
    counts = Counter()
    for a, b, c in combinations_with_replacement(range(3), 3):
        for tail in product(range(-2, 3), repeat=3):
            row = (c, b, a, *tail)
            if determinant(*row) == 0:
                counts[representative(row)] += 1
    return counts


def period():
    """Use columns and the basis 1,U,V,UV. Lowercase u,v here act on the right."""
    identity = eye(4)
    a, b, c, d = (identity.col(k) for k in range(4))
    U = Matrix.hstack(b, 2*a, d, 2*c)
    V = Matrix.hstack(c, 2*a-d, 2*a, 2*c-2*b)
    u = Matrix.hstack(b, 2*a, 2*a-d, 2*b-2*c)
    v = Matrix.hstack(c, d, 2*a, 2*b)
    C = 3*u + v + 4*(v*u-identity)
    W = (U+V+(U*V-identity)*C)/6
    E = Matrix.hstack(-d, -c, b, a)
    return U, V, W, E, C
