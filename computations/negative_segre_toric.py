"""Pentad action, monomial quotient and the marking of three pairs."""
from collections import Counter
from itertools import permutations
import sympy as sp

from negative_segre_model import nodes
from negative_split_pair import distribution
from reflection_humbert import PENTADS, coordinates


def action(w):
    def permute(p):
        return frozenset(frozenset(tuple(sorted((w[i], w[j]))) for i, j in m)
                         for m in p)
    return tuple(PENTADS.index(permute(p)) for p in PENTADS)


def character(w):
    return (-1)**(int(w[0] == 1)+int(w[2] >= 4))


def group():
    return [w for w in permutations(range(6))
            if set(w[:2]) == {0, 1} and w[2]//2 == w[3]//2]


def toric(xs):
    s = xs[0]+xs[1]
    r = xs[2]+xs[3]-xs[4]-xs[5]
    a, p, q = (xs[i]-xs[i+1] for i in range(0, 6, 2))
    h = s**2-r**2+4*a**2-2*(p**2+q**2)
    return s**2, r**2, h, p**2+q**2, 4*(p**2-q**2)**2


def equation():
    s, r, a, p, q = sp.symbols('s r a p q')
    xs = [(s+a)/2, (s-a)/2, (-s+r+2*p)/4,
          (-s+r-2*p)/4, (-s-r+2*q)/4, (-s-r-2*q)/4]
    S, b, h, U, w = toric(xs)
    v = p**2-q**2
    assert sp.expand(16*sum(x**3 for x in xs)-3*(s*h+2*r*v)) == 0
    assert sp.expand(S*h**2-b*w-(s*h+2*r*v)*(s*h-2*r*v)) == 0
    assert sp.expand(h-S+b+2*U-4*a**2) == 0


def marked_sextuple(t):
    xs = coordinates([(0, 1), (1, 0), (1, 1), (-1, 1), (t, 1), (-t, 1)])
    return tuple(map(sp.expand, toric(xs)))


def node_table():
    return Counter((distribution(side), toric(x)) for side, x in nodes())


if __name__ == '__main__':
    equation()
    g = group()
    assert all(character(action(w)) == character(w) for w in g)
    print('Pentad group and marking kernel:', len(g), sum(character(w) == 1 for w in g))
    for (typ, x), k in sorted(node_table().items()):
        print(typ, k, x)
    print('Order four:', marked_sextuple(sp.I))
