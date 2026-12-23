"""Geometric graded comparison of one-shifts in the five sixfold orbits.

Input matrices act on columns.  A,B use t,x,y,z and C,D use t,h,x,y.
O uses any fixed ordered basis.  The output describes isomorphism over the
algebraic closure, even for nonsplit eigenvalues or nonsplit transporters.
"""
from __future__ import annotations

import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp
from sympy.matrices.normalforms import invariant_factors


def _monomial(a):
    return (a[0, 0] == a[1, 1] == 0) or (a[0, 1] == a[1, 0] == 0)


def _multiplier(a):
    return a[0, 0]*a[1, 1]+a[0, 1]*a[1, 0]


def normalize(kind, matrix):
    """Validate a projective representative and fix the first column when possible."""
    m = sp.Matrix(matrix)
    if m.shape != (4, 4) or any(not x.is_Rational for x in m) or not m.det():
        raise ValueError('Expected an invertible rational 4 by 4 matrix')
    if kind == 'O':
        return m
    if kind not in ('A', 'B', 'C', 'D'):
        raise ValueError('Unknown orbit')
    if kind != 'C':
        if not m[0, 0]:
            raise ValueError('The first central letter must be fixed projectively')
        m = m/m[0, 0]
    if kind == 'A':
        a = m[1:3, 1:3]
        sign = 1 if a[0, 0] else -1
        valid = (_monomial(a) and not any(m[1:, 0]) and not any(m[0, 1:3])
                 and not any(m[3, :3]) and m[3, 3] == sign)
    elif kind == 'B':
        d = m[3, 3]
        valid = (bool(d) and m.is_upper and m[1, 1]*d == m[2, 2]*d**2 == 1
                 and m[0, 1] == d*m[1, 2])
    else:
        a, b = m[:2, :2], m[2:, 2:]
        valid = not any(m[2:, :2])
        if kind == 'C':
            valid &= _monomial(a) and _multiplier(a) == b.det()
        else:
            valid &= a[1, 0] == 0 and b.det() == 1
    if not valid:
        raise ValueError(f'Matrix outside the projective group of {kind}')
    return m


def _smith(matrix, variable):
    """Nonzero Smith factors over a rational polynomial ring, up to constants."""
    values = invariant_factors(matrix, domain=sp.QQ.poly_ring(variable))
    return [sp.Poly(x, variable, domain=sp.QQ).monic() for x in values if x != 0]


def _polynomial_similarity(p, q):
    x, t = sp.symbols('x t')
    left, right = (_smith(x*sp.eye(4)-a, x) for a in (p, q))
    # A root t has to be nonzero, as both matrices are invertible.
    allowed = sp.Poly(t**4-p.det()/q.det(), t, domain=sp.QQ)
    for u, v in zip(left, right, strict=True):
        if u.degree() != v.degree():
            return False
        for j, (a, b) in enumerate(zip(u.all_coeffs(), v.all_coeffs(), strict=True)):
            allowed = allowed.gcd(sp.Poly(a-t**j*b, t, domain=sp.QQ))
    return allowed.degree() > 0


def _filiform_similarity(p, q):
    if p[3, 3] != q[3, 3]:
        return False
    d = sp.Symbol('d')
    variables = sp.symbols('a b r s v')
    a, b, r, s, v = variables
    h = sp.Matrix([[1, d*a, b, v], [0, 1/d, a, s], [0, 0, 1/d**2, r], [0, 0, 0, d]])
    m, rhs = sp.linear_eq_to_matrix([sp.expand(d**2*x) for x in h*p-q*h], variables)
    factors = _smith(m, d)
    augmented = _smith(m.row_join(rhs), d)
    if len(factors) == len(augmented):
        return True
    # Smith factors specialize without cancellation. Rank i needs the first
    # i factors on the left nonzero and factor i+1 on the right zero.
    nonzero = sp.Poly(d, d, domain=sp.QQ)
    for i, factor in enumerate(augmented):
        if not nonzero.rem(factor.sqf_part()).is_zero:
            return True
        if i < len(factors):
            nonzero *= factors[i]
    return False


def _template(kind, swap):
    h = sp.zeros(4)
    if kind == 'A':
        h[0, 0] = sp.Symbol('u')
        h[3, 3] = (-1 if swap else 1)*h[0, 0]
        for i in (1, 2):
            h[i, 3-i if swap else i] = sp.Symbol(f'm{i}')
        for i in range(3):
            h[i, 3] = sp.Symbol(f'v{i}')
    else:
        h[0, int(swap)], h[1, int(not swap)] = sp.symbols('u v')
        if kind == 'D':
            h[0, 1] = sp.Symbol('w')
        for i, j in product(range(4), (2, 3)):
            h[i, j] = sp.Symbol(f'b{i}{j}')
    return h


def _block_similarity(kind, p, q, scale, swap):
    h = _template(kind, swap)
    names = sorted(h.free_symbols, key=str)
    system, _ = sp.linear_eq_to_matrix(list(h*p-scale*q*h), names)
    basis = system.nullspace()
    if not basis:
        return False
    variables = sp.symbols(f'z:{len(basis)}')
    coords = sp.Matrix.hstack(*basis)*sp.Matrix(variables)
    h = h.xreplace(dict(zip(names, coords, strict=True)))
    if kind == 'A':
        return sp.expand(h.det()) != 0
    nonzero = sp.expand(h[:2, :2].det())
    if nonzero == 0:
        return False
    multiplier = _multiplier(h[:2, :2]) if kind == 'C' else h[0, 0]**2
    equation = sp.expand(h[2:, 2:].det()-multiplier)
    if equation == 0:
        return True
    # Every component of the homogeneous quadric lies in det C = 0
    # precisely when the quadric divides (det C)^2, also for a double plane.
    _, remainder = sp.reduced(nonzero**2, [equation], *variables, extension=True)
    return remainder != 0


def equivalent(kind, source, target):
    """Decide geometric graded isomorphism within one specified indexed class."""
    p, q = (normalize(kind, m) for m in (source, target))
    if kind == 'O':
        return _polynomial_similarity(p, q)
    if kind == 'B':
        return _filiform_similarity(p, q)
    if kind == 'C':
        t = sp.sqrt(p[2:, 2:].det()/q[2:, 2:].det())
        scales = (t, -t)
    else:
        scales = (sp.S.One,)
    return any(_block_similarity(kind, p, q, scale, swap)
               for scale in scales for swap in ([False] if kind == 'D' else [False, True]))


def load(path):
    data = json.loads(path.read_text())
    if not isinstance(data, list) or len(data) != 16 or any(type(a) not in (int, str) for a in data):
        raise ValueError('Expected sixteen integers or rational strings in row-major order')
    return sp.Matrix(4, 4, [sp.Rational(a) for a in data])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('orbit', choices=list('ABCDO'))
    parser.add_argument('source', type=Path)
    parser.add_argument('target', type=Path)
    args = parser.parse_args()
    try:
        answer = equivalent(args.orbit, load(args.source), load(args.target))
    except (ValueError, TypeError, OSError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(dict(orbit=args.orbit, graded_isomorphic=bool(answer))))


if __name__ == '__main__':
    main()
