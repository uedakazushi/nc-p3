"""All four origins on split-coordinate integral nodal quartics.

Input triples (D,b,c) must be in the chart of thm:nodal-quartic-orbits.
The two branches of the isomorphism scheme have explicit coordinates over
the input field. Matrices are for generators, so their transposes act on points.
"""
from __future__ import annotations

import argparse
import json

from sympy import Poly, QQ, Rational, S, Symbol, diag, eye

Z = Symbol('z')


def parameters(values):
    d, b, c = map(Rational, values)
    if d in (0, 1) or b*c == d**2:
        raise ValueError('Expected D != 0,1 and b*c != D**2')
    return d, b, c


def rotated(target, shift):
    """Return U^shift(B,C), where U(B,C)=(E*C,B)."""
    if shift not in range(4):
        raise ValueError('Expected an offset in 0,1,2,3')
    e, b, c = target
    for _ in range(shift):
        b, c = e*c, b
    return b, c


def equation(source, target, shift, reverse):
    """Square-free monic polynomial, with 1 denoting an empty chart."""
    d, b, c = parameters(source)
    target = parameters(target)
    if reverse:
        d, b, c = 1/d, c/d**2, b/d**2
    e = target[0]
    u, v = rotated(target, shift)
    if d != e:
        return Poly(1, Z, domain=QQ)
    f = Poly(Z**4-e**shift, Z, domain=QQ)
    for g in (Z**2*b-u, Z**2*c-v):
        f = f.gcd(Poly(g, Z, domain=QQ))
    return f.monic()


def matrices(d, e, shift, reverse, z=Z):
    """Projective maps from the first source edge to the given target offset."""
    def generator(i):
        if reverse:
            m = diag(d**i, z**3, z**2, z)*eye(4)[[0, 3, 2, 1], :]
        else:
            m = diag(1, z, z**2, z**3)
        # The last edge meets the first at parameter -E*u on the normalization.
        if shift+i == 4:
            m = m*diag(1, -S.One/e, S.One/e**2, -S.One/e**3)
        return m.T
    return generator(0), generator(1)


def compare(source, target=None):
    source = parameters(source)
    target = source if target is None else parameters(target)
    charts, geometric, rational = [], [], []
    for j in range(4):
        for reverse in (False, True):
            f = equation(source, target, j, reverse)
            if not f.degree():
                continue
            if j not in geometric:
                geometric.append(j)
            factors = f.factor_list()[1]
            if any(g.degree() == 1 for g, _ in factors) and j not in rational:
                rational.append(j)
            charts.append(dict(shift=j, branches='exchange' if reverse else 'preserve',
                               count=int(f.degree()), polynomial=str(f.as_expr()),
                               field_factors=[str(g.monic().as_expr()) for g, _ in factors]))
    result = dict(matching_shifts=geometric, rational_shifts=rational, charts=charts)
    if source == target:
        result.update(minimum_period=4//len(geometric), rational_period=4//len(rational))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('values', nargs='+', metavar='coefficient',
                        help='D b c for one window, or D b c E B C for a comparison')
    args = parser.parse_args()
    try:
        if len(args.values) not in (3, 6):
            parser.error('expected one or two triples')
        out = compare(args.values[:3], args.values[3:] or None)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(out))


if __name__ == '__main__':
    main()
