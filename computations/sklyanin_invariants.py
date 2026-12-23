"""Marked Jacobian and geometric indexed class from ordered bidegree (2,2) equations.

Accept JSON files with an 'equation' matrix, or the 'rows' of a six-plane.
An equation alone determines the Jacobian, marking and minimum period of
any such edge. Projective equivalence over Q needs the torsor data as well.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
from math import gcd, isqrt
from pathlib import Path

from sympy import Matrix, Poly, Rational, Symbol, eye

INVERSE = Matrix([[0, 0, 2], [0, -1, 0], [2, 0, 0]])


def _square(x):
    return x >= 0 and isqrt(x.p)**2 == x.p and isqrt(x.q)**2 == x.q


def quotient_key(a, u, v):
    a, u, v = map(Rational, (a, u, v))
    if u:
        return 'u', a/u**2, v**2/u**3
    if a:
        return 'a', v**4/a**3
    if v:
        return ('v',)
    raise ValueError('Expected a nonzero weighted point')


def section(a, u, v):
    """Equation of the two projections x and (y-v)/(x-u)."""
    return Matrix([[0, 0, 1], [-1, 0, u], [u, -2*v, u**2+a]])/2


def coefficients(h):
    """The polynomial invariants in order a,u,v, including singular inputs."""
    if h.shape != (3, 3):
        raise ValueError('Expected a 3 by 3 coefficient matrix')
    t = INVERSE*h*INVERSE*h.T
    u = t.trace()/3
    return -((t-u*eye(3))**2).trace()/2, u, 4*h.det()


@dataclass(frozen=True)
class Parameters:
    """A smooth short Weierstrass equation with a marked finite point."""
    a: Rational
    u: Rational
    v: Rational

    def __post_init__(self):
        for name in ('a', 'u', 'v'):
            value = getattr(self, name)
            if not isinstance(value, (int, Rational)):
                raise ValueError('Use exact rational parameters')
            object.__setattr__(self, name, Rational(value))
        if not self.discriminant:
            raise ValueError('Singular bidegree equation')

    @property
    def b(self):
        return self.v**2-self.u**3-self.a*self.u

    @property
    def discriminant(self):
        return -4*self.a**3-27*self.b**2

    @property
    def symmetry(self):
        return gcd(*(n for x, n in ((self.u, 2), (self.v, 3), (self.a, 4)) if x))

    @property
    def key(self):
        """Equal keys characterize geometric indexed equivalence."""
        return quotient_key(self.a, self.u, self.v)

    def rational_scales(self, target):
        """Scales of the marked Jacobian only. No assertion about the torsor."""
        if self.key != target.key:
            return ()
        z = Symbol('z')
        for x, y, n in ((self.u, target.u, 2), (self.v, target.v, 3),
                        (self.a, target.a, 4)):
            if x:
                roots = Poly(x*z**n-y, z, domain='QQ').ground_roots()
                return tuple(sorted(r for r in roots if self.scaled(r) == target))
        raise ArithmeticError('All coordinates zero')

    def scaled(self, r):
        return Parameters(self.a*r**4, self.u*r**2, self.v*r**3)

    @property
    def double_x(self):
        if not self.v:
            return None
        return ((3*self.u**2+self.a)/(2*self.v))**2-2*self.u

    @property
    def killed_by_four(self):
        x = self.double_x
        return x is None or x**3+self.a*x+self.b == 0

    def halves_x(self, c):
        """Finite rational x-coordinates with a rational point doubling to x=c."""
        x = Symbol('x')
        a, b = self.a, self.b
        f = x**4-2*a*x**2-8*b*x+a**2-4*c*(x**3+a*x+b)
        return tuple(sorted(r for r in Poly(f, x, domain='QQ').ground_roots()
                            if _square(r**3+a*r+b)))

    @property
    def rational_period(self):
        if not self.v:
            return 1
        return 1 if any(self.halves_x(x) for x in self.halves_x(self.double_x)) else 2

    def record(self):
        d = self.symmetry
        return dict(a=str(self.a), b=str(self.b), u=str(self.u), v=str(self.v),
                    j=str(-6912*self.a**3/self.discriminant),
                    branch_discriminant=str(self.discriminant),
                    geometric_key=list(map(str, self.key)),
                    marked_group_order=d, projection_group_order=4*d,
                    indexed_projective_order=16*d,
                    geometric_graded_classes={1: 16, 2: 14, 3: 8, 4: 13}[d],
                    mark_killed_by_four=self.killed_by_four,
                    geometric_period=1, rational_period=self.rational_period)


def parameters(h):
    if not all(x.is_Rational for x in h):
        raise ValueError('Expected rational coefficients')
    return Parameters(*coefficients(h))


def load(path):
    data = json.loads(path.read_text())
    if not isinstance(data, dict):
        raise ValueError('Expected an object with equation or rows')
    if 'equation' in data:
        return parameters(Matrix([[Rational(x) for x in row] for row in data['equation']]))
    if 'rows' in data:
        from edge_sites import load_rows
        from sklyanin_edge import recognize
        return parameters(recognize(load_rows(path)).equation)
    raise ValueError('Missing equation or rows')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path)
    parser.add_argument('second', type=Path, nargs='?')
    args = parser.parse_args()
    try:
        data = load(args.first)
        result = data.record()
        if args.second:
            target = load(args.second)
            result = dict(first=result, second=target.record(),
                          geometrically_isomorphic=data.key == target.key,
                          rational_marked_jacobian_scales=list(map(str, data.rational_scales(target))))
    except (OSError, ValueError, KeyError, TypeError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
