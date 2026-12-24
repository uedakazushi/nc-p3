"""Descent of cyclic-five classes after forgetting both input frames."""
from __future__ import annotations

import argparse
import json
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import gcd, lcm

from flint import fmpz
from sympy import (Matrix, Poly, QQ, Rational, S, Symbol, diag, expand, eye, factorint,
                   kronecker_product, sqrt)


Z = Symbol('z')
PHI = Poly(Z**4+Z**3+Z**2+Z+1, Z, domain=QQ)
REAL = Poly(Z**2-Z-1, Z, domain=QQ)


def _parameter(s):
    if isinstance(s, str):
        s = Fraction(s)
    s = S(s)
    if s.is_Rational is not True or s in (0, 1):
        raise ValueError('Expected a rational parameter other than 0 or 1')
    return s


def _factors(s):
    for n, sign in [(abs(s.p), 1), (s.q, -1)]:
        for p, e in factorint(n).items():
            if not fmpz(int(p)).is_prime():
                raise ArithmeticError('Prime factor not certified')
            yield int(p), sign*int(e)


def _order(p):
    return {0: 1, 1: 1, 4: 2, 2: 4, 3: 4}[p % 5]


def translation_degree(s):
    """Minimum degree for the class of a nonidentity translation, also for S5."""
    s = _parameter(s)
    d = 2 if s < 0 else 1
    for p, e in _factors(s):
        f = _order(p)
        d = lcm(d, f//gcd(e, f))
    return d


def _norm(x, modulus):
    return modulus.resultant(x) if x else S.Zero


def _near(x, modulus):
    n = modulus.degree()
    for shift in product((0, 1), repeat=n):
        a = Poly.from_list([int(x.nth(j)//1)+shift[j] for j in range(n)][::-1], Z, domain=QQ)
        if abs(_norm(x-a, modulus)) < 1:
            return a
    raise ArithmeticError('Expected a norm-Euclidean remainder')


def _prime(p, f, modulus):
    if f == modulus.degree():
        return Poly(p, Z, domain=QQ)
    factors = Poly(modulus.as_expr(), Z, modulus=p).factor_list()[1]
    q = next(x for x, _ in factors if x.degree() == f)
    a = Poly(p, Z, domain=QQ)
    b = Poly(q.as_expr(), Z, domain=QQ)
    while b:
        v = _near(a*b.invert(modulus) % modulus, modulus)
        a, b = b, (a-v*b) % modulus
    if abs(_norm(a, modulus)) != p**f:
        raise ArithmeticError('Incorrect norm of prime generator')
    return a


def _prescribed(s, modulus):
    real = modulus == REAL
    x = Poly(1, Z, domain=QQ)
    for p, e in _factors(s):
        order = _order(p)
        f = (2 if order == 4 else 1) if real else order
        if e % f:
            raise ValueError('The prescribed norm has an impossible valuation')
        y = _prime(p, f, modulus)
        if e < 0:
            y = y.invert(modulus)
        x = (x*y**(abs(e)//f)) % modulus
    if real and _norm(x, modulus) == -s:
        x = x.mul(Poly(Z, Z, domain=QQ)) % modulus
    if _norm(x, modulus) != s:
        raise ValueError('Incorrect norm or negative cyclotomic target')
    return x


def _block(a, b):
    # Coefficient of sqrt(5) in (a+b*sqrt(5))*(x+y*sqrt(5))^2.
    return (b, 2*a, 5*b)


def _isotropic(blocks):
    """Search by increasing boxes. Each block is an indefinite or definite binary form."""
    scale = lcm(*(int(q.q) for block in blocks for q in block))
    forms = [tuple(int(scale*t) for t in block) for block in blocks]
    radius = 1
    while True:
        pairs = [(x, y) for x in range(radius+1) for y in range(-radius if x else 0, radius+1)]
        values = [{a*x*x+b*x*y+c*y*y: (x, y) for x, y in pairs} for a, b, c in forms]
        for i, first in values[0].items():
            for j, second in values[1].items():
                last = values[2].get(-i-j)
                if last is not None and any(first+second+last):
                    return first, second, last
        radius *= 2


def _quadratic(s):
    u = _prescribed(s, REAL)
    b = u.nth(1)/2
    a = u.nth(0)+b
    # beta=(-5+sqrt(5))/2=(z^2-z^-2)^2.
    blocks = [_block(Rational(-5, 2), Rational(1, 2)), _block(a, b),
              _block(5*(a-b)/2, (5*b-a)/2)]
    (x, y), (h, j), (v, w) = _isotropic(blocks)
    return a, b, (x, y), (h, j), (v, w)


def _red(x):
    """Reduce powers of z with coefficients in a characteristic-zero field."""
    out = [S.Zero]*5
    for (n,), c in Poly(x, Z, domain='EX').terms():
        out[n % 5] += c
    return expand(sum((out[i]-out[4])*Z**i for i in range(4)))


def _sigma(x, j=1):
    return _red(x.subs(Z, Z**pow(2, j, 5)))


def _conjugates(x):
    return tuple(_sigma(x, j) for j in range(4))


def _product(*args):
    p = S.One
    for x in args:
        p = _red(p*x)
    return p


def norm_element(s):
    """Return (D, alpha) with N(alpha)=s over Q(sqrt(D)), or None for degree four."""
    s = _parameter(s)
    degree = translation_degree(s)
    if degree == 4:
        return None
    if degree == 1:
        return 1, _prescribed(s, PHI).as_expr()
    a, b, x, y, w = _quadratic(s)
    root = _red(1+2*Z+2*Z**4)
    xi = Z**2-Z**3
    beta = _red(xi**2)
    u = a+b*root
    x, y, w = [c+d*root for c, d in (x, y, w)]
    delta = _red(beta*x**2+u*y**2-beta*u*w**2)
    if not delta.is_Rational or not delta:
        raise ArithmeticError('Expected a nonzero rational value')
    den = Poly(_red(y+xi*w), Z, domain=QQ)
    alpha = _red((sqrt(delta)+xi*x)*den.invert(PHI).as_expr())
    if _product(*_conjugates(alpha)) != s:
        raise ArithmeticError('Invalid quadratic norm witness')
    squarefree = -1 if delta < 0 else 1
    for p, e in _factors(delta):
        if e % 2:
            squarefree *= p
    if squarefree in (1, 5):
        raise ArithmeticError('The quadratic extension should be disjoint')
    return squarefree, alpha


def _act(rows, g):
    return rows*kronecker_product(eye(4), g).T


def rational_shifts(s):
    """Representatives for the identity and three multipliers (two coincide as classes in S5)."""
    s = _parameter(s)
    e = eye(16)
    r = Matrix.vstack(e[2, :]+e[8, :], e[7, :]+e[13, :], *[
        e[4*j+k, :]+e[4*k+j, :]+t*e[5*i, :]
        for i, (j, k, t) in enumerate([(2, 3, s), (3, 0, s), (0, 1, 1/s), (1, 2, 1)])])
    m = diag(1, s, 1, 1)*eye(4)[[1, 2, 3, 0], :]
    return [_act(r, m**(-j)) for j in range(4)]


def _exceptional_frame(s):
    """Return R, a transposition and a disjoint three-cycle in rational coordinates."""
    if s == 16:
        e = eye(16)
        # On sum y_i=0 the four quadrics are y_i^2-y_4^2 with y_4=-sum_{i<4} y_i.
        row = Matrix(1, 16, list(eye(4)))
        r = Matrix.vstack(*[
            e[4*i+j, :]+e[4*j+i, :]-2*row/3
            for i in range(4) for j in range(i+1, 4)])
        x = eye(4)[[1, 0, 2, 3], :]
        w = Matrix.vstack(eye(4)[[0, 1, 3], :], -Matrix.ones(1, 4))
    elif s == Rational(-16, 9):
        # Free entries in order 01, 03, 11, 12, 13, 33.
        a, b, c, d, f, h = (eye(6)[i, :] for i in range(6))
        g = 3*f+3*(c-h)/2
        j = -2*(b+d)
        r = Matrix.vstack(3*c, a, g, b, a, c, d, f, g, d, 6*c-3*h, j, b, f, j, h).T
        delta = Matrix([[0, -3], [1, 0]])
        x = diag(delta, delta)
        w = diag(eye(2), (delta-eye(2))/2)
    else:
        raise ValueError('Expected 16 or -16/9')
    return r, x, w


def exceptional_models(s):
    """The three additional rational representatives for either symmetric group."""
    r, x, w = _exceptional_frame(_parameter(s))
    return {key: _act(r, g.inv()) for key, g in [('2', x), ('3', w), ('3,2', x*w)]}


def _symmetric_rows(lam):
    """Write the four coefficients of the conjugate quadrics in the basis 1,z,z^2,z^3."""
    ij = list(combinations_with_replacement(range(4), 2))
    cols = []
    for i, j in ij:
        q = _red(2*Z**(i+j)-lam*(Z**(4*i+3*j)+Z**(3*i+4*j)))
        cols.append([q.coeff(Z, n) for n in range(4)])
    rows = []
    q = Matrix(cols).T.to_DM(extension=True).to_field()
    for v in q.nullspace(divide_last=True).to_Matrix().tolist():
        row = [S.Zero]*16
        for c, (i, j) in zip(v, ij, strict=True):
            row[4*i+j] += c
            row[4*j+i] += c
        rows.append(row)
    if len(rows) != 6:
        raise ArithmeticError('Expected four independent quadrics')
    return Matrix(rows)


def translation_model(s):
    """Return the field polynomial and six relations for the translation class.

    Coefficients are rational, in Q(sqrt(D)) for the polynomial z^2-D, or
    polynomial expressions in z modulo the fifth cyclotomic polynomial.
    """
    s = _parameter(s)
    return _model(s, norm_element(s))


def _model(s, cert):
    if cert is None:
        h = diag(Z**4, Z**3, Z, Z**2)
        return PHI.as_expr(), _act(rational_shifts(s)[0], h)
    d, alpha = cert
    a, b, c, _ = _conjugates(alpha)
    lam = _product(a, b, a, b, c)/s
    h = Matrix([[0, 0, 0, -1], [1, 0, 0, -1], [0, 1, 0, -1], [0, 0, 1, -1]])
    return (Z-1 if d == 1 else Z**2-d), _act(_symmetric_rows(lam), h.inv())


def _record(q, degree, d):
    if degree == 1:
        values = [q]
    elif degree == 2:
        t = sqrt(d)
        q = expand(q)
        y = q.conjugate() if d < 0 else q.xreplace({t: -t})
        values = [expand((q+y)/2), expand((q-y)/(2*t))]
    else:
        q = _red(q)
        values = [q.coeff(Z, j) for j in range(4)]
    if not all(v.is_Rational for v in values):
        raise ArithmeticError('Expected rational coefficients')
    return [str(v) for v in values]


def models(s):
    """Represent all geometric classes over fields of least degree."""
    s = _parameter(s)
    cert = norm_element(s)
    f, r = _model(s, cert)
    p = Poly(f, Z, domain=QQ)
    degree = p.degree()
    d = None if cert is None else cert[0]
    t = dict(degree=degree, polynomial=[str(c) for c in p.all_coeffs()[::-1]],
             rows=[[_record(q, degree, d) for q in row] for row in r.tolist()])
    if cert is not None:
        t['norm_witness'] = [_record(cert[1].coeff(Z, i), degree, d) for i in range(4)]

    def encode(m):
        return [[str(c) for c in row] for row in m.tolist()]

    shifts = [encode(m) for m in rational_shifts(s)]
    group = 'S5' if s in (16, Rational(-16, 9)) else 'F20'
    data = dict(parameter=str(s), group=group, shifts=shifts, translation=t)
    if group == 'S5':
        data['extra'] = {key: encode(m) for key, m in exceptional_models(s).items()}
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('s', type=Fraction, help='rational s other than zero or one')
    parser.add_argument('--degree', action='store_true', help='only the minimum for a translation')
    args = parser.parse_args()
    if args.s in (0, 1):
        parser.error('Expected a rational parameter other than 0 or 1')
    print(json.dumps(translation_degree(args.s) if args.degree else models(args.s)))


if __name__ == '__main__':
    main()
