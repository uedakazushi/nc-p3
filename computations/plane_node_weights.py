"""The five fixed point indices and the two quadric conditions."""
from itertools import combinations
from math import prod
import sympy as sp


def indices(u):
    return [prod((x+y)/(x-y) for y in map(sp.sympify, u) if x != y)
            for x in map(sp.sympify, u)]


def quadric(u, weights):
    return (sum((1-w)*x for x, w in zip(u, weights)),
            sum(w*x*x for x, w in zip(u, weights))-
            sum(w*x for x, w in zip(u, weights))**2)


def nonresonant(w):
    return sum(w) == 1 and all(sum(t) != 0 for i in range(1, 5) for t in combinations(w, i))


def coefficients(u, w):
    z = sp.Symbol("z")
    f = prod(z-x for x in u)
    d = (f-f.subs(z, -z))/(2*z)
    s = sum(w[i]*prod(z-u[j] for j in range(5) if j != i) for i in range(5))
    return sp.Poly(sp.cancel(s-d), z)


if __name__ == "__main__":
    u = [1, 2, 3, 4, 5]
    w = indices(u)
    print("indices", w, "in the open set", nonresonant(w))
    print("equations", quadric(u, w), quadric([sp.S.One/x for x in u], w))
    print("polynomial discrepancy", coefficients(u, w))
