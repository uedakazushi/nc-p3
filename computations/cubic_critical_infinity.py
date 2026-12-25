"""The five alternative zeros of a differential, tested simultaneously over Q."""

from functools import cache
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_critical_residue import t, sample


def data():
    for v, point, h in sample():
        r = 1/h.det()
        s = h.inv()
        yield v, r, point, 2*r*s*sp.Matrix(s.diagonal().T)


@cache
def check():
    rows = list(data())
    assert len({v for v, *_ in rows}) == 8
    f = sp.Poly(sum(r*sp.prod(t-y for y, *_ in rows if y != v)
                    for v, r, *_ in rows), t, domain=sp.QQ).monic()

    def mod(v):
        return sp.Poly(v, t, domain=sp.QQ).rem(f).as_expr()

    def inv(v):
        return sp.invert(v, f.as_expr(), t)

    def reduce3(v):
        return v.applyfunc(mod)
    a = [inv(v-t) for v, *_ in rows]
    num = sp.zeros(3, 1)
    den = 0
    for ai, (_, r, dv, dr) in zip(a, rows):
        num += r*mod(ai**2)*dv-ai*dr
        den += r*mod(ai**2)
    dt = reduce3(num*inv(den))
    beta, db = sp.zeros(3, 1), sp.zeros(3, 1)
    for ai, (_, r, dv, dr) in zip(a, rows):
        da = reduce3(mod(ai**2)*(dt-dv))
        beta += r*da
        db += dr.cross(da)
    wedge = mod(beta.dot(db))
    return f, sp.Poly(wedge, t, domain=sp.QQ)


def table(p=991):
    """Direct calculation at each zero, independently of quotient reduction."""
    def scalar(t):
        t = sp.Rational(t)
        return int(t.p)*pow(int(t.q), -1, p) % p

    def red(m):
        return m.applyfunc(scalar)
    rows = [(scalar(v), scalar(r), red(dv), red(dr)) for v, r, dv, dr in data()]
    poly = sp.Poly(sum(r*sp.prod(t-u for u, *_ in rows if v != u)
                       for v, r, *_ in rows), t, modulus=p).monic()
    ans = {}
    for z in range(p):
        if poly.eval(z):
            continue
        den = 0
        num = sp.zeros(3, 1)
        for v, r, dv, dr in rows:
            a = pow(v-z, -1, p)
            den += r*a*a
            num += r*a*a*dv-a*dr
        dz = red(pow(den, -1, p)*num)
        beta, db = sp.zeros(3, 1), sp.zeros(3, 1)
        for v, r, dv, dr in rows:
            da = red(pow(v-z, -2, p)*(dz-dv))
            beta += r*da
            db += dr.cross(da)
        ans[z] = scalar(beta.dot(db))
    return [int(x) % p for x in poly.all_coeffs()], ans


if __name__ == '__main__':
    f, b = check()
    print('degree, two gcd degrees:', f.degree(), f.gcd(f.diff()).degree(), f.gcd(b).degree())
    print('reduction at 991:', table())
