"""Humbert pentagons for the six marks on a genus two curve.

The calculations use polynomial identities and exact root multiplicities.
The equivalence of the conic criterion with real multiplication is proved
in the manuscript using the two double covers of the plane.
"""

from collections import Counter
from functools import cache
from itertools import chain, combinations, permutations
from math import prod

import sympy as sp

from reflection_jacobian_quotients import pentads


PENTADS = pentads()[0]
X = sp.Symbol('X')


def cycle(t):
    return frozenset(tuple(sorted(e)) for e in zip(t, t[1:]+t[:1]))


def mark(edges):
    """The unique one-factorization in which every matching meets the cycle once."""
    i, = [i for i, p in enumerate(PENTADS) if all(len(edges & m) == 1 for m in p)]
    return i


def cycles():
    found = {cycle(t) for t in permutations(range(6), 5)}
    return Counter(mark(e) for e in found)


def coordinates(points):
    """Use homogeneous coordinates for the ordered sextuple, including infinity."""
    def bracket(m):
        letters = list(chain(*m))
        sign = (-1)**sum(letters[i] > letters[j] for i, j in combinations(range(6), 2))
        return sign*prod(points[i][0]*points[j][1]-points[i][1]*points[j][0]
                         for i, j in m)

    xs = [sp.expand(sum(bracket(m) for m in p)*sp.Rational(1, 4)) for p in PENTADS]
    for i, j in combinations(range(6), 2):
        m, = PENTADS[i] & PENTADS[j]
        assert sp.expand(xs[i]+xs[j]-bracket(m)) == 0
    assert sum(xs) == 0 and sp.expand(sum(x**3 for x in xs)) == 0
    return xs


def wall(xs, x):
    s2 = sum(t**2 for t in xs)
    return sum(t**4 for t in xs)-sp.Rational(1, 4)*s2**2-3*x**4+s2*x**2


@cache
def conic_check():
    """All five vertices, a sixth line at infinity, and three arbitrary parameters."""
    a, b, c = sp.symbols('a b c')
    t = [0, 1, a, b, c]
    xs = coordinates([(z, 1) for z in t]+[(1, 0)])
    p = mark(cycle(list(range(5))))
    assert 2*xs[p] == -a*b+a*c-a-b*c+b+c
    rows = []
    for y, z in zip(t, t[1:]+t[:1]):
        u, v = y+z, y*z
        rows.append((1, u, v, u**2, u*v, v**2))
    m = sp.Matrix(rows)
    coeffs = [(-1)**i*m[:, [j for j in range(6) if j != i]].det(method='domain-ge')
              for i in (3, 4, 5)]
    r = a*b*(a-c)*(b-1)*(c-1)
    d, e, f = [sp.cancel(x/r) for x in coeffs]
    assert sp.expand(d-a*b*c*(a-b)) == 0
    assert e == -a**2*b*c-a**2*c+a*b**2+a*b*c**2-a*b+a*c+b**2*c-b*c**2
    assert f == a**2*c-a*c**2-b**2+b+c**2-c
    polynomial = sp.Poly(wall(xs, xs[p]), a, b, c)
    assert sp.Poly(e**2-4*d*f, a, b, c) == polynomial
    return polynomial.degree_list(), len(polynomial.terms())


@cache
def elliptic_check():
    r, s, t, a = sp.symbols('r s t a')
    xs = coordinates([(z, 1) for z in [r, -r, s, -s, t, -t]])
    pairs = frozenset(((0, 1), (2, 3), (4, 5)))
    selected = [x for x, p in zip(xs, PENTADS) if pairs in p]
    assert selected == [4*r*s*t]*2
    b, c = 1/(1-a), (a-1)/a
    def restrict(f):
        return sp.cancel(sp.expand(f).subs({r**2: a, s**2: b, t**2: c}))

    assert restrict(selected[0]**2) == -16
    s2 = restrict(sum(x**2 for x in xs))
    assert sp.cancel(s2+96-4*(a*a-a+1)**3/(a*a*(a-1)**2)) == 0
    assert restrict(wall(xs, selected[0])) == 0
    q = (a-b)/(a-c)
    j = 256*(1-q+q**2)**3/(q**2*(1-q)**2)
    return sp.cancel(j/(6+s2/16))


def roots_of_pair(a, b, s2):
    """Compute the four unmarked roots from the power sums."""
    s4 = s2**2/4+3*a**4-s2*a**2
    sums = [sp.expand(total-a**n-b**n)
            for n, total in enumerate([0, s2, 0, s4], start=1)]
    coeffs = [sp.Integer(1)]
    for n in range(1, 5):
        coeffs.append(sp.expand(-sum(sums[i]*coeffs[n-1-i] for i in range(n))/n))
    return sum(q*X**(4-i) for i, q in enumerate(coeffs))


def pair_families():
    u, d, k = sp.symbols('u d k')
    g = roots_of_pair(sp.Integer(1), sp.Integer(1), u)
    h = roots_of_pair(1+d, 1-d, 6*(1+d*d))
    assert sp.expand(h-((X**2+X-d**2)**2-(X+1)**2+d**2)) == 0
    f = h.subs(d**2, k)
    assert sp.factor(g.subs(X, -1)) == (u-6)**2/16
    assert sp.factor(g.subs(X, 1)) == (u-38)*(u-6)/16
    assert sp.factor(sp.rem(g, X**2-(u-4)/2, X)) == (u-6)**2/16
    assert sp.factor(sp.rem(f, X**2-k-1, X)) == k
    for v in [d, -d]:
        assert sp.expand(h.subs(X, -1+v)) == d**2
        assert sp.expand(h.subs(X, 1+v)-v*(9*v+8)) == 0
    assert sp.factor(sp.discriminant(g, X)) == -(u-6)**4*(16*u-69)/16
    assert sp.factor(sp.discriminant(f, X)) == -16*k**2*(16*k+27)
    triples = [g.subs(u, 38), 9**4*f.subs({k: sp.Rational(64, 81), X: X/9})]
    assert sp.expand(triples[0]-(X-1)*(X**3+3*X**2-13*X-47)) == 0
    assert sp.expand(triples[1]-(X-1)*(X**3+19*X**2-109*X-2719)) == 0
    special = [g.subs(u, sp.Rational(69, 16)), f.subs(k, -sp.Rational(27, 16))]
    return triples, special


def count_examples():
    """In the cases with no nontrivial projective scalar."""
    values = []
    for xs in [[1]*4+[-2+sp.I, -2-sp.I], [1]*3+[-4, -4, 5],
               [-5, -5, 17, -19, 13, -1], [-5, -3, 13, -15, 11, -1]]:
        assert sum(xs) == 0 and sp.expand(sum(t**3 for t in xs)) == 0
        assert all(a+b != 0 for a, b in combinations(xs, 2))
        assert all(sp.expand(wall(xs, x)) != 0 for x in xs)
        values.append(len(set(xs)))
    return values


if __name__ == '__main__':
    print('Pentagons per pentad', sorted(cycles().values()))
    print('Tangency polynomial', conic_check())
    print('Elliptic j multiplier', elliptic_check())
    triples, special = pair_families()
    print('Two triple exclusions', [sp.factor(t) for t in triples])
    print('Two extra symmetries', [sp.factor(t) for t in special])
    print('No exclusions', count_examples())
