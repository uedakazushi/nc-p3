"""Exact identities for the covers of degrees five, four and eight.

We check the exceptional pentads of H_c, the genus three curve, its
binary invariants and stable limits, and the lower bound for the Lie
algebra of monodromy from pair collisions.
"""

from functools import cache
from itertools import combinations

import sympy as sp

from reflection_humbert import coordinates

x, y, z, t, u, c, k, b, s = sp.symbols('x y z t u c k b s')


def p(z):
    return -z**3*(z**2-5*z+40)/64


def octic(u, k):
    return -135*u**8+256*k*u**5-640*k*u**4+4096*k**2


@cache
def quintic():
    a1, a2 = [(1+sign*sp.sqrt(5))/2 for sign in (1, -1)]
    d1, d2 = [(1+sign*2*sp.I)/5 for sign in (1, -1)]
    xs = coordinates([(r, 1) for r in (a1, a1, a2, a2, d1, d2)])
    sums = [sp.expand(sum(q**j for q in xs)) for j in range(1, 5)]
    assert sums == [0, -6, 0, 114]
    remaining = [s/5**sp.Rational(j, 2)-1 for j, s in enumerate(sums, start=1)]
    coeffs = [sp.Integer(1)]
    for n in range(1, 5):
        coeffs.append(-sum(remaining[i]*coeffs[n-1-i] for i in range(n))/n)
    d = sum(a*x**(5-i) for i, a in enumerate(coeffs))
    assert sp.factor(d.diff(x)) == (5*x+2)**2*(5*x**2+4)/25
    assert -d.subs(x, -sp.Rational(2, 5)) == sp.Rational(272, 3125)
    assert sp.expand(d+(272+64*c)/3125+64*(p(5*x+2)-c)/3125) == 0
    assert sp.expand(64*(p(5*x+2)-27)+125*(x+1)*(5*x**2+4)**2) == 0
    other = sp.resultant(p(5*x+2)-c, x*x+sp.Rational(7, 5), x)
    return sp.cancel(p(sp.Integer(7))), sp.expand(other*1024)


def fiber_product():
    eq = u**4*(z*z-5*z+40)+64*k*(z-u)
    assert sp.cancel((p(z)-k*(t+1)**3/t**4).subs(t, u/(z-u))+z**3*eq/(64*u**4)) == 0
    assert sp.expand(sp.discriminant(eq, z)-octic(u, k)) == 0
    assert sp.expand(octic(b*x, b**4)-b**8*octic(x, 1)-256*(b-1)*b**8*x**5) == 0
    return sp.factor(sp.discriminant(octic(x, k), x))


def transvectant(f, g, n):
    return sp.expand(sum((-1)**i*sp.binomial(n, i)
                         *sp.diff(f, x, n-i, y, i)*sp.diff(g, x, i, y, n-i)
                         for i in range(n+1)))


@cache
def invariants():
    f = -135*x**8+256*b*x**5*y**3-640*x**4*y**4+4096*y**8
    q = transvectant(f, f, 6)
    assert sp.expand(q+169869312000*x*x*(b*b*x*x-2*b*x*y+2656*y*y)) == 0
    i2 = transvectant(f, f, 8)
    i3 = transvectant(transvectant(f, f, 4), f, 8)
    i5 = transvectant(q*q, f, 8)
    return i2, i3, sp.factor(i5/(i2*i3))


def boundary():
    f = octic(u, k)
    l = 3*u*u-16*u+128
    g = 15*u**4+160*u**3-4096*u-16384
    assert sp.expand(f.subs(k, -256)+l*l*g) == 0
    assert sp.discriminant(l*g, u) != 0 and sp.gcd(l, f.diff(k).subs(k, -256)) == 1
    h = sp.symbols('h')
    normalized = octic(x, 1)+256*(b-1)*x**5
    small = sp.expand(normalized.subs({x: h**3*u, b: h**(-15)}))
    large = sp.expand(h**40*normalized.subs({x: u/h**5, b: h**(-15)}))
    return (sp.factor(small.subs(h, 0)), sp.factor(large.subs(h, 0)/u**4))


def eight():
    q = (135+10*s-s**2)/(4*s)
    parameter = sp.factor(q**4*s/64)
    assert sp.cancel(octic(q, parameter)) == 0
    critical = s*s-2*s+81
    numerator = sp.fraction(sp.cancel(parameter.diff(s)))[0]
    assert sp.rem(numerator, critical, s) == 0
    assert sp.rem(sp.fraction(sp.cancel(parameter+256))[0], critical, s) == 0
    return parameter


def binary_rank(rows):
    pivots = {}
    for v in rows:
        while v:
            n = v.bit_length()
            if n not in pivots:
                pivots[n] = v
                break
            v ^= pivots[n]
    return len(pivots)


def monodromy():
    """The even part of F2^8 modulo the constant vector has dimension six."""
    basis = [1 << i for i in range(6)]+[63, 0]
    def square(v):
        return sum(v << (6*i) for i in range(6) if v & (1 << i))
    rows = {(i, j): square(basis[i] ^ basis[j]) for i, j in combinations(range(8), 2)}
    sums = [rows[a] ^ rows[b] for a, b in combinations(rows, 2) if set(a).isdisjoint(b)]
    return len(rows), binary_rank(rows.values()), len(sums), binary_rank(sums)


if __name__ == '__main__':
    print('Extra exclusions', quintic())
    print('Discriminant', fiber_product())
    print('Invariants', invariants())
    print('The two factors at infinity', boundary())
    print('Eight branch points', eight())
    print('Pairs and disjoint pairs with ranks', monodromy())
