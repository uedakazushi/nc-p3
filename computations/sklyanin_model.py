"""Two alternating sets of six relations above the full pure-square AS quotient.

The arguments are rational a u v, or U V W with --quotient. The latter selects
one rational lift, not a rational form prescribed by the user. A quotient point
on the discriminant has other orbits besides this nonclosed representative.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import json

from sympy import Matrix, Rational, diag, eye, kronecker_product

from sklyanin_invariants import Parameters, _square, quotient_key


def relations(a, u, v):
    """Polynomial formula, valid also as a matrix at a singular marking."""
    g = u*u+a
    w = eye(16)
    A, B, C, D = (w[4*i:4*i+4, :] for i in range(4))
    r = Matrix.vstack(
        B[0, :]-A[1, :],
        C[0, :]-B[2, :]+u*A[2, :]-v*A[0, :],
        C[2, :]-B[1, :]+v*A[2, :]-u*A[1, :]-g*A[0, :],
        B[3, :]-u*A[3, :]+D[0, :]-u*A[1, :]-g*A[0, :]+2*v*A[2, :]-2*B[1, :],
        D[3, :]-u*B[3, :]-D[1, :]-u*D[0, :]-g*B[0, :]+2*v*B[2, :],
        C[3, :]-D[2, :]-u*B[2, :]-g*A[2, :]+v*A[3, :])
    even = diag(1, 1, -1, 1)
    odd = eye(4)
    odd[1, :] = Matrix([[-u, -1, 0, 1]])
    flip = [4*(i % 4)+i//4 for i in range(16)]
    return r, (r*kronecker_product(even, odd))[:, flip]


def _rational(x):
    if not isinstance(x, (int, Rational)):
        raise ValueError('Expected an exact rational number')
    return Rational(x)


@dataclass(frozen=True)
class Model:
    a: Rational
    u: Rational
    v: Rational

    def __post_init__(self):
        for name in ('a', 'u', 'v'):
            object.__setattr__(self, name, _rational(getattr(self, name)))
        if not self.v and not 3*self.u**2+self.a:
            raise ValueError('Singular marking: a pure tensor prevents AS regularity')

    @classmethod
    def from_quotient(cls, U, V, W):
        """Lift a weighted point by scaling with W when W is nonzero."""
        U, V, W = map(_rational, (U, V, W))
        u = U/3
        a = V-3*u*u
        if W:
            return cls(W*W*a, W*u, W*W)
        return cls(a, u, 0)

    @property
    def quotient(self):
        return 3*self.u, 3*self.u**2+self.a, self.v**2

    @property
    def geometric_key(self):
        return quotient_key(self.a, self.u, self.v)

    @property
    def b(self):
        return self.v**2-self.u**3-self.a*self.u

    @property
    def multiple_root(self):
        if 4*self.a**3+27*self.b**2:
            return None
        return -3*self.b/(2*self.a) if self.a else Rational(0)

    @property
    def kind(self):
        r = self.multiple_root
        return 'smooth' if r is None else ('node' if r else 'cusp')

    @property
    def rational_period(self):
        r = self.multiple_root
        if r is None:
            return Parameters(self.a, self.u, self.v).rational_period
        delta = self.u-r
        return 1 if _square(delta) or _square(-3*r*delta) else 2

    @property
    def edges(self):
        return relations(self.a, self.u, self.v)

    def record(self):
        r = self.multiple_root
        if r is None:
            data = Parameters(self.a, self.u, self.v).record()
            order = data['indexed_projective_order']
            count = data['geometric_graded_classes']
            embedded = 0
        elif r:
            order, count, embedded = (4, 4, 2) if self.v else (8, 5, 2)
        else:
            order, count, embedded = 1, 1, 3
        first, second = self.edges
        return dict(a=str(self.a), u=str(self.u), v=str(self.v), b=str(self.b),
                    normalized_quotient=list(map(str, self.quotient)),
                    geometric_key=list(map(str, self.geometric_key)),
                    curve=self.kind, multiple_root=None if r is None else str(r),
                    indexed_projective_order=order, geometric_graded_classes=count,
                    embedded_length=embedded, isolated_length=4-embedded,
                    geometric_period=1, rational_period=self.rational_period,
                    rows=[list(map(str, row)) for row in first.tolist()],
                    next_rows=[list(map(str, row)) for row in second.tolist()])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quotient', action='store_true', help='interpret inputs as U,V,W')
    parser.add_argument('values', nargs=3, metavar='value')
    args = parser.parse_args()
    try:
        create = Model.from_quotient if args.quotient else Model
        data = create(*map(Rational, args.values)).record()
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(data))


if __name__ == '__main__':
    main()
