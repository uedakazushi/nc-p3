"""Test for the finite-stabilizer boundary of the pure-square component.

The input is a rational six-plane in the same row convention as sklyanin_edge.
The conic of directions at the singular point recovers the normalization.
Geometric tests and rational comparisons do not require a rational smooth point.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

from sympy import Expr, Matrix, Poly, Rational, Symbol, diag, eye, kronecker_product, sqrt, zeros

from edge_sites import load_rows
from sklyanin_edge import Outside, _quadrics, _require, maximal_minors, sparse
from sklyanin_invariants import _square
from sklyanin_model import relations

MON = tuple(combinations_with_replacement(range(3), 2))
FOUR = {m: i for i, m in enumerate(combinations_with_replacement(range(3), 4))}


def _pair(v, m, w):
    return (v.T*m*w)[0]


def _coeff(m):
    return Matrix([m[i, j]+(m[j, i] if i != j else 0) for i, j in MON])


def _singular(a, b):
    h = next((a+i*b for i in range(5) if (a+i*b).det()), None)
    _require(h is not None, 'pencil has no nonsingular member')
    t = Symbol('t')
    f = Poly((t*h+b).det(), t, domain='QQ')
    d = f.gcd(f.diff())
    _require(d.degree() in (1, 2), 'wrong determinant multiplicity')
    m = d.sqf_part()
    _require(m.degree() == 1, 'expected a single repeated root')
    q = b-m.TC()/m.LC()*h
    _require(q.rank() == 3, 'singular quadric is not a cone')
    p, = q.nullspace()
    _require(not _pair(p, h, p), 'vertex does not lie on the base curve')
    cut = next(i for i, x in enumerate(p) if x)
    c = eye(4)[:, [i for i in range(4) if i != cut]]
    return p, c, c.T*q*c, c.T*h*c, c.T*h*p, d.degree()


def _multiply(x):
    """Products of x with all six quadratic monomials in three variables."""
    m = zeros(15, 6)
    for i, a in enumerate(MON):
        for j, b in enumerate(MON):
            m[FOUR[tuple(sorted(a+b))], j] = x[i]
    return m


def _systems(rows, vertex, complement, cone, other, linear):
    # Projection from the vertex. Work on the smooth plane conic before splitting.
    q = _coeff(cone)
    basis = eye(6)[:, [j for j in range(6) if j != next(i for i, x in enumerate(q) if x)]]
    left = Matrix.vstack(*[_coeff(linear*v+v.T*linear.T).T
                           for v in (complement[i, :] for i in range(4))])
    left -= vertex*_coeff(other).T
    frame = basis.row_join(q)
    left = (left*frame.inv().T)[:, :5]*basis.T
    _require(left.rank() == 4, 'quartics on the conic do not span')
    reduce4 = Matrix.hstack(*_multiply(q).T.nullspace()).T
    products = [reduce4*_multiply(left[i, :])*basis for i in range(4)]
    equations = []
    for row in rows.tolist():
        equations.append(Matrix.hstack(*(sum((row[4*i+j]*products[i] for i in range(4)),
                                            zeros(9, 5)) for j in range(4))))
    ker = Matrix.vstack(*equations).nullspace()
    _require(len(ker) == 1, 'expected one right hand linear system')
    right = ker[0].reshape(4, 5)*basis.T
    _require(right.rank() == 4, 'degenerate image on the right')
    return left, right


Z = Symbol('S')


@dataclass(frozen=True)
class Field:
    """The tangent directions split over Q or over Q[S]/(S^2-d)."""
    d: Rational | None = None

    def reduce(self, x):
        if isinstance(x, int):
            return Rational(x)
        if self.d is None or not x.has(Z):
            return x
        f = x.expand()
        # The normalization uses only multiplication before each reduction.
        if f.is_polynomial(Z):
            return sum(a*self.d**(i//2)*(Z if i % 2 else 1)
                       for (i,), a in Poly(f, Z, domain='QQ').terms())
        raise ArithmeticError('Use the quadratic field division method')

    def bar(self, x):
        return self.reduce(x).subs(Z, -Z)

    def ratio(self, x, y):
        y = self.reduce(y)
        if not y:
            raise ZeroDivisionError('Zero denominator')
        return self.reduce(x*self.bar(y))/self.reduce(y*self.bar(y))

    def square_roots(self, x):
        x = self.reduce(x)
        if not x:
            return (Rational(0),)
        if self.d is None:
            return (sqrt(x), -sqrt(x)) if _square(x) else ()
        a, b = x.subs(Z, 0), x.coeff(Z)
        if not b:
            if _square(a):
                return sqrt(a), -sqrt(a)
            if _square(a/self.d):
                t = sqrt(a/self.d)*Z
                return t, -t
            return ()
        norm = a*a-self.d*b*b
        if _square(norm):
            for n in (sqrt(norm), -sqrt(norm)):
                if _square((a+n)/2):
                    t = sqrt((a+n)/2)
                    y = t+b*Z/(2*t)
                    assert self.reduce(y*y-x) == 0
                    return y, -y
        return ()

    def fourth_roots(self, x):
        return tuple(y for a in self.square_roots(x) for y in self.square_roots(a))


def _parametrize(cone, other, linear, exponent):
    """d(z)=w0+z*b+omega*z^2*w_inf, through the two preimages of the node."""
    _require(linear.rank() == 1, 'singular linear part')
    x, y = linear.T.nullspace()
    if not _pair(y, cone, y):
        x, y = y, x
        if not _pair(y, cone, y):
            y = x+y
    a = _pair(y, cone, y)
    _require(a != 0, 'line in the conic')
    center = x-y*(_pair(x, cone, y)/a)
    disc = -_pair(center, cone, center)/a
    _require((disc == 0) == (exponent == 2), 'inconsistent tangent cone')
    field = Field() if _square(disc) else Field(disc)
    if disc:
        root = sqrt(disc) if field.d is None else Z
        w0, w_inf = center+root*y, center-root*y
        mid = cone.inv()*linear
    else:
        w_inf = center
        v = next(e for e in eye(3).columnspace() if _pair(e, cone, w_inf))
        w0 = v-_pair(v, cone, v)/(2*_pair(v, cone, w_inf))*w_inf
        mid, = (Matrix.hstack(w0, w_inf).T*cone).nullspace()
    for w in ((w_inf, w0) if disc else (w_inf,)):
        _require(field.reduce(_pair(w, other, w)) != 0, 'a line in the base locus')
    omega = -_pair(mid, cone, mid)/(2*field.reduce(_pair(w0, cone, w_inf)))
    t = Matrix.hstack(w0, mid, omega*w_inf)
    matrix = zeros(6, 5)
    for i, (a, b) in enumerate(MON):
        for j, k in product(range(3), repeat=2):
            matrix[i, j+k] += t[a, j]*t[b, k]
    matrix = matrix.applyfunc(field.reduce)
    _require(_coeff(cone).T*matrix == zeros(1, 5), 'parametrization on the conic')
    return field, 1/omega if field.d is not None else None, matrix


def _coefficient(x, field, j):
    a, b = x[:, j], x[:, 4]
    i = next((i for i in range(4) if b[i]), None)
    _require(i is not None, 'base point at infinity')
    value = field.ratio(a[i], b[i])
    _require((a-value*b).applyfunc(field.reduce) == zeros(4, 1), 'linear system at the singularity')
    return value


def _mapped(rows, left, right, field):
    return (rows*kronecker_product(left, right)).applyfunc(field.reduce)


def _cusp(rows, left, right, field):
    from math import comb
    l, m = (-_coefficient(x, field, 3) for x in (left, right))
    t = (l-m)/2
    _require(t != 0, 'zero additive marking')
    change = Matrix(5, 5, lambda i, j: comb(i, j)*(l/4)**(i-j)*t**j if i >= j else 0)
    first = Matrix([[0, 0, 0, 0, 1], [0, 0, 1, 0, 0],
                    [0, 1, 0, 0, 0], [1, 0, 0, 0, 0]])
    second = Matrix([[0, 0, 1, 2, 1], [1, 2, 1, 0, 0],
                     [0, 1, 2, 2, 1], [1, 2, 3, 2, 1]])
    frames = []
    for x, standard in ((left, first), (right, second)):
        columns = [0, 1, 2, 4]
        y = x*change
        frame = y[:, columns]*standard[:, columns].inv()
        _require(frame.det() and frame*standard == y, 'cusp frame')
        frames.append(frame)
    mapped = _mapped(rows, *frames, field)
    _require(mapped.col_join(relations(0, 1, 1)[0]).rank() == 6, 'embedded structure at the cusp')
    return Boundary(field, *frames)


def _node(rows, x, y, field, c):
    rho, sigma = (_coefficient(a, field, 0) for a in (x, y))
    _require(rho and sigma, 'degenerate gluing')
    left, right = x[:, 1:], y[:, 1:]
    data = _mapped(rows, left, right, field)
    i = next((i for i in range(6) if data[i, 8]), None)
    _require(i is not None, 'undetermined vertex correspondence')
    t = field.ratio(-data[i, 2], data[i, 8])
    _require(t != 1 and field.reduce(t*t*sigma-rho) == 0, 'multiplicative marking')
    for r in data.tolist():
        _require(not field.reduce(r[7]+t*r[13]) and not field.reduce(t*r[8]+r[2]),
                 'normalized nodal equations')
    if field.d is not None:
        assert field.reduce(t*field.bar(t)) == 1
        assert all(field.reduce(field.bar(a)*a) == c**4 for a in (rho, sigma))
    return Boundary(field, left, right, c, rho, sigma, t)


@dataclass
class Boundary:
    field: Field
    left: Matrix
    right: Matrix
    c: Rational | None = None
    rho: Expr | None = None
    sigma: Expr | None = None
    t: Expr | None = None

    @property
    def geometric_key(self):
        if self.t is None:
            return ('cusp',)
        value = self.field.reduce(self.t+self.field.ratio(Rational(1), self.t))
        assert value.is_Rational
        return 'node', value

    @property
    def rational_period(self):
        if self.t is None:
            return 1
        f = self.field
        for x in (self.t, -self.t):
            for root in f.square_roots(x):
                if f.d is None or f.reduce(root*f.bar(root)) == 1:
                    return 1
        return 2

    @property
    def order(self):
        return 1 if self.t is None else 8 if self.t == -1 else 4

    def rational_counts(self):
        """Order of the rational projective group and number of graded classes."""
        if self.t is None:
            return 1, 1
        f = self.field
        n = 4 if f.d is not None and _square(-f.d) else 2
        if self.t == -1:
            for h in f.fourth_roots(f.reduce(self.rho**2)):
                if f.d is None or f.reduce(h*f.bar(h)) == self.c**2:
                    return 2*n, n//2+3
        return n, n if self.rational_period == 1 else 0

    def record(self):
        order, classes = self.rational_counts()
        data = dict(finite_pure_square_boundary=True, geometric_key=list(map(str, self.geometric_key)),
                    indexed_projective_order=self.order,
                    rational_projective_order=order, rational_graded_classes=classes,
                    geometric_graded_classes={1: 1, 4: 4, 8: 5}[self.order],
                    rational_period=self.rational_period, geometric_period=1)
        if self.t is not None:
            data.update(t=str(self.t), rho=str(self.rho), sigma=str(self.sigma),
                        square_value_ratio=str((2+self.geometric_key[1])/4))
            if self.field.d is not None:
                data.update(S_squared=str(self.field.d), conjugation_constant=str(self.c))
        return data

    def rational_maps(self, other):
        """All projective pairs on point coordinates, from this edge to other."""
        if self.geometric_key != other.geometric_key:
            return []
        f = self.field
        if self.t is None:
            return [(_normalize(other.left*self.left.adjugate(), f),
                     _normalize(other.right*self.right.adjugate(), f))]
        if (f.d is None) != (other.field.d is None):
            return []
        if f.d is not None:
            ratio = other.field.d/f.d
            if not _square(ratio):
                return []
            root = sqrt(ratio)*Z
        else:
            root = Z
        t, rho, sigma = (x.subs(Z, root) for x in (other.t, other.rho, other.sigma))
        l, r = other.left.subs(Z, root), other.right.subs(Z, root)
        result = []
        for inverse in (False, True):
            if f.reduce(t*self.t-1 if inverse else t-self.t):
                continue
            power = f.reduce(rho*self.rho) if inverse else f.ratio(rho, self.rho)
            for h in f.fourth_roots(power):
                if f.d is not None:
                    norm = other.c*self.c if inverse else other.c/self.c
                    if f.reduce(h*f.bar(h)) != norm:
                        continue
                def matrix(source, target, coefficient):
                    if inverse:
                        block = Matrix([[0, 0, h, 0], [0, h*h, 0, 0],
                                        [h**3, 0, 0, 0], [0, 0, 0, coefficient]])
                    else:
                        block = diag(h, h*h, h**3, h**4)
                    m = target*block.applyfunc(f.reduce)*source.adjugate()
                    return _normalize(m, f)
                result.append((matrix(self.left, l, rho), matrix(self.right, r, sigma)))
        return result


def _normalize(x, field):
    m = x.applyfunc(field.reduce)
    pivot = next(c for c in m if c)
    m = m.applyfunc(lambda c: field.ratio(c, pivot))
    if not all(c.is_Rational for c in m) or not m.det():
        raise ArithmeticError('Nonrational or singular projective representative')
    return m


def recognize(rows):
    if rows.shape != (6, 16) or not all(x.is_Rational for x in rows) or rows.rank() != 6:
        raise ValueError('Expected a rational matrix of size 6 by 16 and rank 6')
    minor = maximal_minors([sparse(r) for r in rows.tolist()])
    p, c, q, h, b, m = _singular(*_quadrics(minor))
    field, twist, matrix = _parametrize(q, h, b, m)
    left, right = (x*matrix for x in _systems(rows, p, c, q, h, b))
    if m == 2:
        return _cusp(rows, left, right, field)
    return _node(rows, left, right, field, twist)


def _rows(m):
    return [list(map(str, row)) for row in m.tolist()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path)
    parser.add_argument('second', type=Path, nargs='?')
    parser.add_argument('--maps', action='store_true', help='include every rational projective pair on points')
    args = parser.parse_args()
    file = args.first
    try:
        x = recognize(load_rows(file))
        y = x
        result = x.record()
        if args.second:
            file = args.second
            y = recognize(load_rows(file))
            result = dict(first=x.record(), second=y.record(),
                          geometrically_isomorphic=x.geometric_key == y.geometric_key)
        if args.second or args.maps:
            maps = x.rational_maps(y)
            result.update(rationally_isomorphic=bool(maps), rational_count=len(maps))
            if args.maps:
                result['point_maps'] = [dict(left=_rows(l), right=_rows(r)) for l, r in maps]
    except Outside as exc:
        result = dict(finite_pure_square_boundary=False, file=str(file), failed_test=str(exc))
    except (OSError, KeyError, ValueError, TypeError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
