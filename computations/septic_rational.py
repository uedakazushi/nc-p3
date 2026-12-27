"""Rational coordinates on the bielliptic septic component Bi_7 where p q lambda is nonzero.

Slots on the first edge use R,S,h,x and R,S,h,Y.  Matrices of relations
have 16 rows indexed by the two letters in lexicographic order.
See sections/septic_rational_chart.tex for the two charts and descent.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import json

import sympy as sp

from component_charts import Chart, X, bracket, edge_ranks, sym, tangent_and_orbit, word
from indexed_comparison import primitive
from verify_septic_bielliptic_forms import intersections


class VanishingPair(ValueError):
    """The ordered coefficients have A = B = 0, so neither chart applies."""


def _rationals(values):
    return tuple(sp.Rational(x) for x in values)


def rational_edge(c, m, n, a, b, u, kappa):
    r, s, h, _ = X
    q = (r**2+s**2/n)/4
    form = kappa*h**2+(r**2-s**2/n)/4
    return sp.Matrix.hstack(
        bracket(0, 1), bracket(0, 2), bracket(1, 2),
        word(3, 0)-word(1, 3)/n-sym(c*q-a*r*s/2+2*form),
        word(3, 1)-word(0, 3)-sym(n*a*q-c*r*s/2),
        word(3, 3)-sym(n*b*q+m*r*s/2+n*u*form))


def alternating_window(edge):
    """Compute the quartic overlap of the edge, its transpose, and the edge."""
    def columns(m):
        return [list(primitive(c)) for c in m.columnspace()]

    forward = columns(edge)
    reverse = columns(edge[[4*j+i for i in range(4) for j in range(4)], :])
    left = intersections(forward, reverse, 2)
    right = intersections(reverse, forward, 2)
    if len(left) != 4 or len(right) != 4:
        raise ValueError('Unexpected cubic overlap')
    line = intersections(left, right, 3)
    if len(line) != 1:
        raise ValueError('Unexpected quartic overlap')
    return sp.Matrix(16, 16, primitive(sp.Matrix(line[0])))


@dataclass(frozen=True)
class Septic:
    """Geometric coordinates and a rational square-class representative."""
    plus: bool
    c: sp.Rational
    m: sp.Rational
    n: sp.Rational
    b: sp.Rational
    u: sp.Rational
    kappa: sp.Rational

    @classmethod
    def chart(cls, values, kappa=1):
        params = _rationals(values)
        if len(params) == 5:
            c, m, n, b, u = params
        elif len(params) == 4:
            c, m, n, u = params
            b = (1+c*u)/2
        else:
            raise ValueError('Expected five plus coordinates or four minus coordinates')
        if not n or not sp.Rational(kappa):
            raise ValueError('Both n and kappa must be nonzero')
        return cls(len(params) == 5, c, m, n, b, u, sp.Rational(kappa))

    @classmethod
    def ordered(cls, values):
        f, p, g, q, d, e, t, lam = _rationals(values)
        if not p*q*lam:
            raise ValueError('Outside these charts: p q lambda must be nonzero')
        kappa = lam*p*q
        f, g = f*q/(lam*p*p), g*p/(lam*q*q)
        d, e, t = d/(lam*q)**2, e/(lam*p)**2, t/kappa
        c, m = f+g, d-e
        a, b = f-g+2*t, 2*(d+e)-c*t
        if not (a or b):
            raise VanishingPair('A = B = 0 gives a pure relation')
        theta = a if a else b
        return cls(bool(a), c, m, theta**2, (d+e)/theta, t/theta, kappa)

    @property
    def a(self):
        return int(self.plus)-2*self.u

    @property
    def delta(self):
        n, u = self.n, self.u
        v = 2*self.b-self.c*u
        return n*(v*v-self.c*v+n*(u*u-self.a*u)-2*self.m)/4 if self.plus else n/4

    @property
    def coordinates(self):
        return (self.c, self.m, self.n) + ((self.b,) if self.plus else ()) + (self.u,)

    def shift(self):
        tail = (-self.b, self.u) if self.plus else (-self.u,)
        return self.chart((-self.c, self.m, self.n, *tail), -self.n*self.kappa)

    def equivalent(self, other, *, rational=False):
        if not self.delta or not other.delta:
            raise ValueError('A pure relation prevents AS comparison')
        if self.coordinates != other.coordinates:
            return False
        return not rational or sp.sqrt(self.kappa/other.kappa).is_Rational

    def period(self, *, rational=False):
        return 1 if self.equivalent(self.shift(), rational=rational) else 2

    def edge(self):
        return rational_edge(self.c, self.m, self.n, self.a, self.b, self.u, self.kappa)

    def pure(self):
        """Return two rational factors of a pure relation when delta vanishes."""
        if self.delta:
            raise ValueError('Expected a vanishing determinant')
        v = 2*self.b-self.c*self.u
        return sp.Matrix([v/2, self.u/2, 0, 1]), sp.Matrix([-self.n*self.u/2, -v/2, 0, 1])

    def window(self):
        if not self.delta:
            raise ValueError('A pure relation prevents AS completion')
        return alternating_window(self.edge())

    def exchange(self, sign=1):
        """Matrices on point coordinates, from left to right and right to left."""
        if self.period() != 1 or sign not in (1, -1):
            raise ValueError('Choose a period-one class and sign 1 or -1')
        t = self.n if self.plus else -self.n
        h = sign*sp.sqrt(-self.n)
        common = sp.diag(1, 1, h, 1)
        common[:2, :2] = sp.Matrix([[0, -1], [t, 0]])
        return common*sp.diag(1, 1, 1, t), common*sp.diag(1, 1, 1, -1)

    def graded(self, sign):
        """Return ordinary relations, over QQ(sqrt(-n)) if necessary."""
        left, _ = self.exchange(sign)
        return sp.kronecker_product(sp.eye(4), left.T)*self.edge()

    def describe(self):
        data = dict(chart='+' if self.plus else '-', coordinates=list(map(str, self.coordinates)),
                    kappa=str(self.kappa), delta=str(self.delta), regular=bool(self.delta))
        if self.delta:
            data.update(geometric_period=self.period(), rational_period=self.period(rational=True))
        else:
            data['pure'] = [list(map(str, factor)) for factor in self.pure()]
        return data


def differential_ranks(example):
    c, m, n, b, u = sp.symbols('c m n b u')
    if example.plus:
        keys = (c, m, n, b, u)
    else:
        keys = (c, m, n, u)
        b = (1+c*u)/2
    r = rational_edge(c, m, n, int(example.plus)-2*u, b, u, example.kappa)
    base = dict(zip(keys, example.coordinates, strict=True))
    return edge_ranks(Chart('C65', base, r, None))


def verify():
    for values in ((1, 1, 2, 1, 1), (0, 1, 2, 0)):
        z = Septic.chart(values)
        top = z.window()
        ranks = tangent_and_orbit(top)+differential_ranks(z)
        assert ranks == (65, 60, 30, 30+len(values))
        assert z.edge().row_join(top).rank() == 6
        print('C65', '+' if z.plus else '-', *ranks, 'period', z.period(), z.period(rational=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group()
    choice.add_argument('--plus', nargs=5, metavar=('C', 'M', 'N', 'B', 'U'))
    choice.add_argument('--minus', nargs=4, metavar=('C', 'M', 'N', 'U'))
    choice.add_argument('--ordered', nargs=8, metavar=('F', 'P', 'G', 'Q', 'D', 'E', 'T', 'LAMBDA'))
    parser.add_argument('--kappa', help='nonzero square-class representative in a chart')
    parser.add_argument('--export', choices=('edge', 'window', 'graded1', 'graded2'))
    args = parser.parse_args()
    if not (args.plus or args.minus or args.ordered):
        if args.kappa or args.export:
            parser.error('Specify a chart or eight ordered coefficients')
        verify()
        return
    if args.ordered and args.kappa:
        parser.error('The ordered data determine kappa')
    try:
        z = (Septic.ordered(args.ordered) if args.ordered
             else Septic.chart(args.plus or args.minus, args.kappa or 1))
        if args.export == 'window':
            result = [int(x) for x in z.window()]
        elif args.export == 'edge':
            result = [str(x) for x in z.edge()]
        elif args.export:
            if z.period(rational=True) != 1:
                raise ValueError('No rational ordinary presentation')
            result = [str(x) for x in z.graded(1 if args.export == 'graded1' else -1)]
        else:
            result = z.describe()
    except VanishingPair as exc:
        if args.export:
            parser.error(str(exc))
        result = dict(regular=False, delta='0', reason=str(exc))
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
