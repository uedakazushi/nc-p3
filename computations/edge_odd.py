"""Geometric isomorphisms for an odd target offset, over the input field."""
from __future__ import annotations

from dataclasses import dataclass
from math import comb

from flint import fmpq_mat, fmpq_poly

from edge_corner import constraints, partner, reverse
from edge_etale import _combinations, _solve, _unit
from edge_field import I, ONE, ZERO
from edge_spectrum import _flint, spectrum


@dataclass
class OddMaps:
    """The shared positions are numbered as in Edge, with input edge (1,2)."""
    shift: int
    polynomial: fmpq_poly
    matrix: list[fmpq_poly]

    @property
    def count(self):
        return self.polynomial.degree()

    def record(self):
        source, target = (1, 2) if self.shift == 1 else (2, 1)
        out = dict(shift=self.shift, count=self.count, source_position=source, target_position=target,
                   polynomial=list(map(str, self.polynomial.coeffs())))
        if self.count:
            out['matrix'] = [[str(x[i]) for i in range(self.count)] for x in self.matrix]
        return out

    @classmethod
    def from_pair(cls, shift, maps, identification=None):
        if not maps.count:
            return cls.empty(shift)

        matrix = maps.left if shift == 1 else maps.right
        if identification is not None:
            matrix = (identification if shift == 1 else identification.inv())*matrix
        return cls(shift, _flint(maps.polynomial.as_expr()), list(map(_flint, matrix)))

    @staticmethod
    def empty(shift):
        return OddMaps(shift, ONE, [])


def _affine_basis(values, images):
    """Row reduce the affine functions, using the unit column to avoid n^2 entries."""
    def pivots(a):
        echelon, rank = a.rref()
        return [next(j for j in range(a.ncols()) if echelon[i, j]) for i in range(rank)]

    cols = pivots(values)
    rows = pivots(values.transpose())
    inv = fmpq_mat([[values[i, j] for j in cols] for i in rows]).inv()
    n = values.nrows()
    return [sum((x*images[j] for x, j in zip(row, cols) if x), fmpq_mat(n, n))
            for row in inv.transpose().tolist()]


def _project(one, images, degree, *, affine=False):
    """Descend projective or affine coordinates with degree copies per point."""
    n = images[0].nrows()
    r, residue = divmod(n, degree)
    if residue or not r:
        raise ArithmeticError('Inconsistent number of conjugate maps')
    if isinstance(one, int):
        power = fmpq_mat(n, 1)
        power[one, 0] = 1
    else:
        power = one
    values = fmpq_mat([(x*power).entries() for x in images]).transpose()
    if affine:
        images = _affine_basis(values, images)
    unit = None if affine else _unit(images)

    def candidates():
        if affine:
            yield sum(((i+1)*x for i, x in enumerate(images)), fmpq_mat(n, n))
        yield from _combinations(images, comb(r, 2))

    for v in candidates():
        z = v if affine else unit.solve(v)
        f = z.charpoly()
        p = f//f.gcd(f.derivative())
        if p.degree() == r:
            if p**degree != f:
                raise ArithmeticError('Unequal multiplicities in the descent')
            break
    else:
        raise ArithmeticError('No separating element for the comparison')
    # Columns of 1,Z,...,Z^(r-1) applied to the unit of the algebra.
    rows = []
    for _ in range(r):
        rows.append(power.entries())
        power = z*power
    powers = fmpq_mat(rows)
    echelon, rank = powers.rref()
    if rank != r:
        raise ArithmeticError('Nonprimitive coordinate')
    pivots = [next(j for j in range(n) if echelon[i, j]) for i in range(r)]

    def select(m):
        return fmpq_mat([[m[i, j] for j in range(m.ncols())] for i in pivots])

    powers = powers.transpose()
    if not affine:
        values = unit.solve(values)
    answer = select(powers).solve(select(values))
    if powers*answer != values:
        raise ArithmeticError('The comparison coordinates did not descend')
    return p, answer.transpose()


def odd_maps(source, target, field, left, right, shift):
    """Inputs are the unshifted six-plane and the desired shifted cut."""
    if shift not in (1, 3):
        raise ValueError('Odd offset expected')
    if not left or not right:
        return OddMaps.empty(shift)
    if field.degree == 1:
        result = spectrum(source, target, left, right, field)
        if result is not None:
            return OddMaps.from_pair(shift, result)
    if shift == 3:
        left, right = right, left
        source, target = reverse(source), reverse(target)
    if any(x.degree() > 0 for g in left for x in g):
        raise ArithmeticError('The shared intertwiner space must be rational')
    forms = constraints(source, target, field)
    if len(left) == 1:
        if partner(left[0], forms, field) is None:
            return OddMaps.empty(shift)
        return OddMaps(shift, fmpq_poly([0, 1]), left[0])
    result = _solve(field, forms, left, right, False)
    if result is None:
        return OddMaps.empty(shift)
    one, x, _ = result
    p, coefficients = _project(one, x, field.degree)
    basis = fmpq_mat([[x[0] for x in g] for g in left]).transpose()
    matrix = [fmpq_poly(row) for row in (basis*coefficients).tolist()]
    return OddMaps(shift, p, matrix)


def inverse(g, f):
    """Inverse of a four by four matrix in the finite etale algebra."""
    def cofactor(i, j):
        a, b, c = [[g[4*u+v] for v in I if v != j] for u in I if u != i]
        return (-1)**(i+j)*sum((a[k]*(b[k-2]*c[k-1]-b[k-1]*c[k-2]) for k in range(3)), ZERO) % f

    adj = [cofactor(j, i) for i in I for j in I]
    det = sum((g[i]*adj[4*i] for i in I), ZERO) % f
    d, u, _ = det.xgcd(f)
    if d != ONE:
        raise ArithmeticError('A projective matrix is singular')
    return [v*u % f for v in adj]


def graded_relations(edge, maps):
    """Six ordinary relations for each shift root, before the graded quotient.

    The input maps must compare the edge to itself. A three-shift yields
    the inverse of a one-shift on the shared position.
    """
    if maps is None:
        return None
    if not maps.count:
        return []
    p = maps.polynomial
    g = inverse(maps.matrix, p) if maps.shift == 1 else maps.matrix
    return [[sum((row[4*i+k]*g[4*j+k] for k in I if 4*i+k in row), ZERO) % p
             for i in I for j in I] for row in edge]
