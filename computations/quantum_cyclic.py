"""From face transports to a cyclic plane quartic with two points and an orientation."""
from itertools import combinations, permutations
from math import prod

import sympy as sp

I = tuple(range(4))
X, Y, W = sp.symbols('X Y W')


def faces(edges):
    def oriented(s):
        a, b, c = s
        return sp.cancel(edges[a, b]*edges[b, c]/edges[a, c])
    return tuple(oriented([j for j in I if j != i])**((-1)**i) for i in I)


def recover(c):
    assert sp.cancel(prod(c)) == 1
    return {(i, j): sp.S.One if i == 0 else
            sp.sympify(c[6-i-j])**((-1)**(6-i-j)) for i, j in combinations(I, 2)}


def relabel(edges, perm):
    def edge(i, j):
        return edges[i, j] if i < j else 1/edges[j, i]
    return {(i, j): edge(perm[i], perm[j]) for i, j in combinations(I, 2)}


def parity(perm):
    return (-1)**sum(perm[i] > perm[j] for i, j in combinations(I, 2))


def check():
    a, b, c = sp.symbols('a b c', nonzero=True)
    roots = (a, b, c, 1/(a*b*c))
    edges = recover(roots)
    return sum(all(sp.cancel(z-roots[i]**parity(p)) == 0
                   for i, z in zip(p, faces(relabel(edges, p))))
               for p in permutations(I))


def curve(roots):
    return (W**4-prod(X-c*Y for c in roots)).expand()


def trace_discriminant(roots):
    return sp.Matrix([[sum(z**(i+j) for z in roots)
                       for i in I] for j in I]).det()


if __name__ == '__main__':
    print('signed relabellings:', check())
    print('two double roots:', curve([2, 2, -sp.S.Half, -sp.S.Half]).factor())
