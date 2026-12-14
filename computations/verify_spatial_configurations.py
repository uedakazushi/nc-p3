#!/usr/bin/env python3
"""Check all triangle overlaps and the binary vector field identities over QQ."""
from functools import lru_cache
from itertools import combinations
import sympy as S


def triangle():
    x, y, z, p, q, r, a, b, c, d, e, f, g, h, i = S.symbols(
        'x y z p q r a b c d e f g h i')
    rules = {'yx': (p, a, b, c), 'zx': (q, d, e, f), 'zy': (r, g, h, i)}

    @lru_cache(None)
    def nf(word, right=False):
        for j in (reversed(range(len(word)-1)) if right else range(len(word)-1)):
            pair = word[j:j+2]
            if pair in rules:
                targets = (pair[::-1], pair[1], pair[0], '')
                return sum(k*nf(word[:j]+m+word[j+2:])
                           for k, m in zip(rules[pair], targets))
        return x**word.count('x')*y**word.count('y')*z**word.count('z')

    poly = S.Poly(nf('zyx')-nf('zyx', True), x, y, z)
    for mon, coef in [(x*y, p*(d*(r-1)-g*(q-1))),
                      (x*z, q*(a*(r-1)-h*(p-1))),
                      (y*z, r*(b*(q-1)-e*(p-1)))]:
        assert S.expand(poly.coeff_monomial(mon)-coef) == 0
    expr = poly.as_expr()
    pure = i*(1-p*q)*x+f*(r-p)*y+c*(q*r-1)*z
    assert S.expand(expr.subs(dict.fromkeys((a, b, d, e, g, h), 0))-pure) == 0
    mixed = (r-1)*(f*y+c*z)-i*(b+e)
    assert S.expand(expr.subs({p: 1, q: 1, a: 0, d: 0, g: 0, h: 0})-mixed) == 0


u, v, s = S.symbols('u v s')


def binary():
    def field(D, f):
        return S.expand(sum(f.diff(x)*a for x, a in zip((u, v), D)))

    def cubic(D):
        return S.expand(u*D[1]-v*D[0])

    def div(D):
        return D[0].diff(u)+D[1].diff(v)

    def verify(D, E, P, Q, expected):
        assert cubic(D) == S.expand(P) and cubic(E) == S.expand(Q)
        H = (field(E, div(D))-field(D, div(E)))/4
        for j, x in enumerate((u, v)):
            assert S.expand(field(E, D[j])-field(D, E[j])-H*x) == 0
        rows = [[S.Poly(f, u, v).coeff_monomial(m) for m in (u*u, u*v, v*v)]
                for f in (*D, *E)]
        minors = [S.Matrix(subset).det() for subset in combinations(rows, 3)]
        assert S.Poly(S.gcd_list(minors), s).monic() == S.Poly(expected, s).monic()

    verify((-3*s*u*u, u*u-2*s*u*v), (2*u*v-s*v*v, 3*v*v),
           (u+s*v)*u*u, (u+s*v)*v*v, 1)
    verify((s*u*u, u*u+s*u*v), (u*u+s*u*v, 2*u*v+s*v*v),
           u**3, u*u*v, s**3)
    verify(((s-1)*u*u, s*u*v), (s*u*v, (s+1)*v*v),
           u*u*v, u*v*v, s*(s-1)*(s+1))


if __name__ == '__main__':
    assert __debug__
    triangle()
    binary()
    print("PASS: triangle overlap, three pencils and rank drop divisors.")
