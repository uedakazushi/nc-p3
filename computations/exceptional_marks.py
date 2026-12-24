"""Covering curves over the exceptional axis of genus two curves.

The twelve changes of parameter permute the flex triple and the two chord
ends independently. We work with all six pentads, even theta markings and
the two extra identifications of the marked elliptic curves.
"""

from collections import Counter
from functools import cache
from itertools import chain, combinations, permutations, product
from math import prod

import sympy as sp

from reflection_humbert import PENTADS

a, x, w, z, h, r, v, t, b, u = sp.symbols('a x w z h r v t b u')
delta = 1+2*z


def image(p, perm):
    return frozenset(frozenset(tuple(sorted((perm[i], perm[j]))) for i, j in m)
                     for m in p)


def counts():
    all_points = set(range(6))
    choices = {frozenset((frozenset(s), frozenset(all_points-set(s))))
               for s in combinations(range(6), 3)}
    def move_theta(q, perm):
        return frozenset(frozenset(perm[k] for k in s) for s in q)

    group = [f+g+(5,) for f, g in product(permutations(range(3)), permutations((3, 4)))]
    stabilizer = [p for p in group if image(PENTADS[0], p) == PENTADS[0]]
    assert stabilizer == [(0, 1, 2, 3, 4, 5), (0, 2, 1, 4, 3, 5)]
    orbits = {frozenset(move_theta(q, p) for p in group) for q in choices}
    swaps = Counter()
    for i, j in combinations(range(6), 2):
        m, = PENTADS[i] & PENTADS[j]
        p = list(range(6))
        for l, k in m:
            p[l], p[k] = k, l
        assert sum(move_theta(q, p) == q for q in choices) == 4
        assert all(image(PENTADS[k], p) == PENTADS[{i: j, j: i}.get(k, k)] for k in range(6))
        cross = sum(k < 3 <= l for k, l in m)
        if (3, 4) in m:
            swaps['chord'] += 1
        else:
            assert {p[3], p[4]} != {3, 4}
            swaps[cross] += 1
    return sorted(map(len, orbits)), (swaps['chord'], swaps[1], swaps[3])


def reduce_poly(f):
    return sp.rem(sp.expand(f), z**2+z+1, z)


@cache
def segre():
    # The brackets use a representative multiplied by a^2 at the last point.
    pts = [(s, 1) for s in [1, z, z**2, a, -a]]+[(-1, a*a)]

    def bracket(m):
        letters = list(chain(*m))
        sign = (-1)**sum(letters[i] > letters[j] for i, j in combinations(range(6), 2))
        return sign*prod(pts[i][0]*pts[j][1]-pts[i][1]*pts[j][0] for i, j in m)

    xs = [reduce_poly(sum(bracket(m) for m in p)*sp.Rational(1, 4)) for p in PENTADS]
    assert sp.expand(xs[0]-(a*a+1)*(a*a-1+delta*a)) == 0
    assert sp.expand(xs[0]-xs[2]-2*(a-1)*(a+1)*(a*a+1)) == 0
    assert sp.expand(xs[5]-xs[3]-(a*a-1)*(a*a-3*a+1)) == 0
    f = 1
    for y in xs:
        f = reduce_poly(f*(a*a*x-y))
    root_poly = x**6+24*x**4+(27*h+90)*x*x-r*x+4-h*h
    ha = a**6+a**(-6)
    ra = 6*delta*(a**3-a**(-3))**2*(a**3+a**(-3))
    assert sp.expand(f-a**12*root_poly.subs({h: ha, r: ra})) == 0
    disc = sp.discriminant(root_poly, x)
    return sp.factor(sp.rem(disc, r*r+108*(h-2)**2*(h+2), r))


def excluded():
    hw = 2-27*w*w*(1-w*w)**2
    y = -3*(4-3*w*w)*(w+1)**2
    quartic = -3*(y*y+16*y+36*hw-72)
    g = sp.cancel(-quartic/(9*(w+1)**2))
    assert sp.degree(g, w) == 6 and sp.Poly(g, w).LC() == 27
    values = sp.Poly(sp.resultant(g, x-hw, w), x).monic()
    bar = sp.Poly(values.as_expr(), x, modulus=7)
    other = sp.Poly((x*x-4)*(x-322)*(x*x+72*x+108), x, modulus=7)
    assert sp.gcd(bar, other*bar.diff()).degree() == 0
    return g, values.as_expr()


def prym():
    q = a*a
    assert sp.rem((q*q-z)-(-z+q*z*z)*(q*z+1), z**3-1, z) == 0
    def j(y):
        return -6912*y**3/(y**3-1)**2
    assert sp.cancel(1/j(q)+1/j(-q)) == sp.Rational(1, 1728)
    b0 = -(v-2)/(16*(v+1))
    b1 = b0.subs(v, -v)
    assert sp.cancel(b1-(4*b0+1)/(4*(32*b0-1))) == 0
    assert sp.cancel(1/(16*b1.subs(v, t*t-2))-3/(t*t)+1) == 0
    return sp.Matrix([[32, -1], [16, 4]])


def period_one():
    q = a*a
    ratio = (x*x+x+1)/((x-1)*(x+1/q))
    rho = sp.cancel(ratio/ratio.subs(x, a))
    assert sp.cancel(rho-rho.subs({a: 1/a, x: 1/x}, simultaneous=True)) == 0
    discriminant = sp.discriminant(sp.fraction(sp.cancel(rho-u))[0], x)
    expected = u**2+6*(t*t-4)*(t-1)*u/(t*t*(t+1))-3*(t*t-4)*(t-1)**2/(t*t*(t+1)**2)
    assert sp.cancel(sp.Poly(discriminant, u).monic().as_expr()-expected.subs(t, a+1/a)) == 0
    return sp.factor(sp.discriminant(expected, u))


if __name__ == '__main__':
    print('Theta orbits and stabilizer types', counts())
    print('Discriminant of the Segre coordinates', segre())
    print('Excluded pentads and images', excluded())
    print('Two involutions', prym().tolist())
    print('Discriminant of the period one locus', period_one())
