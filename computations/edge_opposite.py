"""All two-shift projective maps. Input positions are 1,2 and target positions 3,0.

For a split target frame we can retain the first projective matrix directly.
Otherwise we return the pullbacks of a rational basis of the target algebra,
represented in its completion field. Each pullback has entries in the map algebra.
"""
from __future__ import annotations

from dataclasses import dataclass

from flint import fmpq_mat, fmpq_poly

from edge_corner import PAIRS, constraints, dense, multiply, partner, reverse, transpose
from edge_etale import _solve, _unit
from edge_field import I, ONE, ZERO, Linear, sparse
from edge_odd import _project, inverse
from edge_outer import _nullspace, outer_basis
from edge_spectrum import _flint


@dataclass
class OppositeMaps:
    polynomial: fmpq_poly
    model: str
    target: list | None = None
    matrix: list | None = None
    modulus: fmpq_poly | None = None
    basis: list | None = None
    images: list | None = None

    @property
    def count(self):
        return self.polynomial.degree()

    def record(self):
        out = dict(shift=2, source_position=1, target_position=3, count=self.count,
                   polynomial=list(map(str, self.polynomial.coeffs())))
        if self.count:
            def rows(a, size):
                return [[str(x[j]) for j in range(size)] for x in a]

            out.update(model=self.model, target_edge=[rows(dense(r), self.modulus.degree())
                                                     for r in self.target],
                       modulus=list(map(str, self.modulus.coeffs())))
            if self.matrix is not None:
                out.update(matrix=rows(self.matrix, self.count))
            else:
                out.update(basis=[rows(a, self.modulus.degree()) for a in self.basis],
                           images=[rows(a, self.count) for a in self.images])
        return out

    @staticmethod
    def empty():
        return OppositeMaps(ONE, 'empty')

    @classmethod
    def split(cls, maps, target, model='completion'):
        if not maps.count:
            return cls.empty()
        return cls(_flint(maps.polynomial.as_expr()), model, target,
                   matrix=list(map(_flint, maps.left)), modulus=fmpq_poly([0, 1]))


def _identity(n):
    a = fmpq_mat(n, n)
    for i in range(n):
        a[i, i] = 1
    return a


def _evaluate(p, b, identity):
    a = fmpq_mat(b.nrows(), b.ncols())
    for x in reversed(p.coeffs()):
        a = a*b+x*identity
    return a


def _assemble(blocks, n):
    """Sixteen n by n multiplication operators as one matrix on four copies."""
    rows = [a.tolist() for a in blocks]
    return fmpq_mat([sum((rows[4*i+j][l] for j in I), []) for i in I for l in range(n)])


def _operators(g, b, basis, modulus):
    """Multiplication by all entries of G^{-1} D_s G."""
    n = b.nrows()
    identity = _identity(n)
    if _evaluate(modulus, b, identity):
        raise ArithmeticError('Invalid point parameter on the invariant summand')
    u = _assemble(g, n)
    v = u.inv()
    for a in basis:
        d = _assemble([_evaluate(p, b, identity) for p in a], n)
        rows = (v*d*u).tolist()
        for i, j in PAIRS:
            yield fmpq_mat([row[j*n:(j+1)*n] for row in rows[i*n:(i+1)*n]])


def _implicit(data, left, basis, field):
    one, x, _, b = data
    n = b.nrows()
    unit = _unit(x)
    normalized = [unit.solve(a) for a in x]
    identity = _identity(n)
    g = [sum((a*_evaluate(v[j], b, identity) for a, v in zip(normalized, left, strict=True)
              if v[j]), fmpq_mat(n, n)) for j in range(16)]
    return one, list(_operators(g, b, basis, field.q))


def _explicit(pairs, basis, field):
    """The product of one copy of the point field for each split pair."""
    d, n = field.degree, len(pairs)*field.degree
    one = fmpq_mat(n, 1)
    images = [fmpq_mat(n, n) for _ in range(256)]
    t = fmpq_poly([0, 1])
    for i, (g, _) in enumerate(pairs):
        one[d*i, 0] = 1
        inv = inverse(g, field.q)
        values = [x for a in basis for x in multiply(multiply(inv, a, field), g, field)]
        for m, v in zip(images, values, strict=True):
            for j in range(d):
                for k, x in enumerate(v):
                    m[d*i+k, d*i+j] = x
                v = field.times(t, v)
    return one, images


def descend(source, other, left, right, pairs=None):
    """Overlapping and disjoint point and map fields are treated the same way."""
    field = other.field
    target = other.edges[3]
    if not left or not right:
        return OppositeMaps.empty()
    if field.degree <= 1:
        raise ValueError('Use the split comparison for rational targets')
    if pairs is None:
        forms = constraints(source, target, field)
    if pairs is None and len(left) == 1:
        h = partner(left[0], forms, field)
        pairs = [] if h is None else [(left[0], h)]
    if pairs is None:
        data = _solve(field, forms, left, right, False, with_parameter=True)
        if data is None:
            return OppositeMaps.empty()
    elif not pairs:
        return OppositeMaps.empty()
    basis = outer_basis(other.edges[2], field)
    if pairs is None:
        one, images = _implicit(data, left, basis, field)
    else:
        one, images = _explicit(pairs, basis, field)
    p, answer = _project(one, images, field.degree, affine=True)
    values = list(map(fmpq_poly, answer.tolist()))
    return OppositeMaps(p, 'completion', target, modulus=field.q, basis=basis,
                        images=[values[i:i+16] for i in range(0, 256, 16)])


def _column_space(edge, basis, field):
    """Descend the 24-dimensional space of matrices with columns in edge."""
    free, proj = field.quotient(edge, 16)
    if len(free) != 10:
        raise ArithmeticError('A six-dimensional relation space is required')
    d = field.degree
    eq = fmpq_mat(40*d, 64)
    for i, j in PAIRS:
        for k in I:
            for s, a in enumerate(basis):
                for r, c in proj[4*i+k].items():
                    for t, x in enumerate(field.times(c, a[4*k+j])):
                        eq[(10*j+r)*d+t, 16*i+s] += x
    rows = _nullspace(eq)
    if len(rows) != 24:
        raise ArithmeticError('The column space did not descend')
    return rows


def _six_rows(rows, p):
    """Select six rows per closed point. The pivot columns may differ."""
    values = [[ZERO]*16 for _ in range(6)]
    for q, exponent in p.factor()[1]:
        if exponent != 1:
            raise ArithmeticError('A reduced map algebra is required')
        q = q/q.leading_coefficient()
        f = Linear(q)
        selected = f.echelon(sparse(x % q for x in row) for row in rows)
        if len(selected) != 6:
            raise ArithmeticError('Invalid rank for the second relation space')
        co = p//q
        scale = f.inverse(co % q)
        for out, i in zip(values, sorted(selected), strict=True):
            for j, x in selected[i].items():
                out[j] += co*f.times(scale, x)
    return values


def two_relations(edge, maps):
    """Second six-plane on slots 2,1 for every marked two-periodic presentation.

    The maps must compare this edge to its own opposite cut. A basis is given
    over the entire finite map algebra, even for disjoint residue fields.
    """
    if maps is None:
        return None
    if not maps.count:
        return []
    p = maps.polynomial
    if maps.matrix is not None:
        source = reverse(edge.inner) if maps.model == 'alternating' else edge.edges[2]
        back = transpose(inverse(maps.matrix, p))
        algebra = Linear(p)
        return [multiply(dense(row), back, algebra) for row in source]
    forms = _column_space(edge.edges[2], maps.basis, edge.field)
    # Apply the 16 by 16 pullback matrix to four blocks of each descended row.
    x = fmpq_mat([v[j:j+16] for v in forms for j in range(0, 64, 16)])
    y = fmpq_mat([[a[t] for a in row for t in range(maps.count)] for row in maps.images])
    data = (x*y).tolist()

    def block(i, j):
        start = j*maps.count
        return fmpq_poly(data[i][start:start+maps.count])

    rows = [[block(4*r+i, 4*k+j) for i, k in PAIRS] for r in range(24) for j in I]
    return _six_rows(rows, p)
