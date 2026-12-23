"""Stable pure-square AS recognition from an arbitrary ordered rational edge.

No need to assume AS, choose a closed point, factor the determinant quartic,
or search through bijections of the vertices. Return the elliptic pencils,
the eight bilinear forms of the graph, diagonal lifts of a quotient basis,
and the intrinsic (2,2) equation in the two projective lines.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from itertools import combinations, product
import json
from pathlib import Path

from flint import fmpq, fmpq_mat
from sympy import Matrix, Rational, eye, kronecker_product, zeros

from edge_sites import load_rows
from sklyanin_invariants import parameters
from finite_rank_recognition import (I, add, evaluation_cubics, maximal_minors,
                                     minor_cokernel, monomials, reduction, sparse)

TWO = monomials(2)
THREE = monomials(3)
FOUR = monomials(4)


class Outside(ValueError):
    """The six-plane is not in the stable pure-square locus."""


def _require(ok, reason):
    if not ok:
        raise Outside(reason)


def _word(a, b):
    return tuple(sorted(a+b))


def _piece(forms, degree, extra):
    """The degree-th products of forms of the same initial degree."""
    index = {w: j for j, w in enumerate(monomials(degree+extra))}
    return [{index[_word(m, w)]: x for w, x in p.items()} for m in monomials(extra) for p in forms]


def _project(rows, degree):
    words = monomials(degree)
    free, proj = reduction(rows, len(words))
    return len(free), {w: proj[j] for j, w in enumerate(words)}


def _syzygies(vectors, size):
    """Kernel of the column family, with sparse rational coefficients."""
    table = [{} for _ in range(size)]
    for j, v in enumerate(vectors):
        for i, c in v.items():
            if c:
                table[i][j] = fmpq(c)
    free, proj = reduction(table, len(vectors))
    return [[Rational(str(proj[i].get(j, 0))) for i in range(len(vectors))]
            for j in range(len(free))]


def _cube(t):
    result = {}
    for a in product(I, repeat=3):
        m = tuple(sorted(a))
        result[m] = result.get(m, 0)+t**sum(a)
    return {m: fmpq(x) for m, x in result.items() if x}


def _quadrics(minors):
    j6 = _piece(minors, 4, 2)
    _require(_project(j6, 6)[0] == 28, 'degree-six dimension')
    for t in range(13):
        size, q = _project(j6+_piece([_cube(t)], 3, 3), 6)
        if size == 12:
            break
    else:
        raise Outside('no separating linear form')
    # q * S_4 must be zero modulo J_6 + ell^3 S_3.
    cols = [{size*j+i: x for j, m in enumerate(FOUR)
             for i, x in q[_word(m, w)].items()} for w in TWO]
    ker = _syzygies(cols, size*len(FOUR))
    _require(len(ker) == 2, 'quadratic pencil')

    def matrix(poly):
        h = zeros(4)
        for (i, j), x in zip(TWO, poly, strict=True):
            h[i, j] += x
            h[j, i] += x
        return h

    return list(map(matrix, ker))


def _coeff(m):
    """Coefficients of x^t m x, without requiring symmetry."""
    return {(i, j): fmpq(str(v)) for i, j in TWO
            if (v := m[i, j]+(m[j, i] if i != j else 0))}


def _operator(a, b):
    h = next((a+t*b for t in range(5) if (a+t*b).det()), None)
    _require(h is not None, 'singular pencil')
    d = b*h.inv()
    p = d.charpoly().as_poly()
    _require(p.gcd(p.diff()).degree() == 0, 'multiple root of the determinant quartic')
    return d


def _vertex_ideal(a, b):
    # The six alternating products span the ideal of the four dual eigenpoints.
    d = _operator(a, b)
    forms = []
    for i, j in combinations(I, 2):
        m = zeros(4)
        m[i, :] = d[:, j].T
        m[j, :] = -d[:, i].T
        forms.append(_coeff(m))
    return forms


def _reduce(f, im):
    out = {}
    for w, x in f.items():
        add(out, im[w], x)
    return out


def _side(rel):
    minors = maximal_minors(rel)
    pencil = _quadrics(minors)
    vertex = _vertex_ideal(*pencil)
    _, curve = _project(_piece([_coeff(m) for m in pencil], 2, 2), 4)
    _, points = _project(_piece(vertex, 2, 2), 4)
    _require(not any(_reduce(f, curve) for f in minors), 'quartics on curve')
    _require(not any(_reduce(f, points) for f in minors), 'quartics on vertices')
    return pencil, curve, minor_cokernel(minors, 4)


def _graph(rel, curve):
    """A single triple of rows suffices if its cofactor vector is generically nonzero."""
    c = evaluation_cubics(rel)
    for start in range(0, 80, 4):
        cols = []
        for i, j in product(I, repeat=2):
            col = {}
            for k, w in enumerate(THREE):
                x = c[start+3-j, k]
                if x:
                    add(col, curve[_word((i,), w)], -x if j % 2 else x)
            cols.append(col)
        if any(cols):
            cofactor = [{w: (-1)**j*c[start+3-j, k] for k, w in enumerate(THREE)
                         if c[start+3-j, k]} for j in I]
            return Matrix(_syzygies(cols, len(FOUR))), cofactor
    raise ArithmeticError('The recognized elliptic graph has no nonzero cofactor')


def _linear_graph(graph):
    """Does the graph extend to a projective map of the two ambient spaces?"""
    kill = Matrix.hstack(*graph.nullspace()).T
    # Pullback on linear forms has columns g_j. Test g_i y_j - g_j y_i.
    equations = []
    for i, j in combinations(I, 2):
        eq = zeros(kill.rows, 16)
        for a in I:
            eq[:, 4*a+i] = kill[:, 4*a+j]
            eq[:, 4*a+j] = -kill[:, 4*a+i]
        equations.append(eq)
    kernel = Matrix.vstack(*equations).nullspace()
    if not kernel:
        return None
    if len(kernel) != 1 or not kernel[0].reshape(4, 4).det():
        raise ArithmeticError('An extension must be projectively unique and invertible')
    return kernel[0].reshape(4, 4)


def _diagonal(graph, rows, pencil):
    """Recover the matched second endomorphism without decomposing the quartic."""
    d = _operator(*pencil)
    left = kronecker_product(d, eye(4))
    spaces = [rows]
    for _ in range(3):
        spaces.append(spaces[-1]*left.T)
    dual = Matrix.vstack(*spaces).nullspace()
    if len(dual) != 4:
        raise ArithmeticError('Expected the span of four vertex pairs')
    pairs = [s.reshape(4, 4) for s in dual]
    u = Matrix.vstack(*pairs)
    v = Matrix.vstack(*[d.T*s for s in pairs])
    ind = u.T.rref()[1]
    h = u.extract(ind, I).inv()*v.extract(ind, I)
    if u*h != v:
        raise ArithmeticError('The vertex evaluations are incompatible')
    diff = left-kronecker_product(eye(4), h)
    diag = Matrix.hstack(*(diff*graph.T).nullspace()).T*graph
    if diag.rows != 2 or diag.col_join(rows).rank() != 8:
        raise ArithmeticError('Missing the diagonal complement')
    return diag, (d, h)


def _projection(forms, degree):
    free, a = reduction(_piece(forms, 2, degree-2), len(monomials(degree)))
    words = monomials(degree)
    return [words[i] for i in free], {w: a[i] for i, w in enumerate(words)}


def _times(forms, words):
    """Symmetric products on the elliptic curve in a quotient monomial basis."""
    basis, p = _projection(forms, 2*len(words[0]))
    m = fmpq_mat(len(basis), len(words)**2)
    for j, (a, b) in enumerate(product(words, repeat=2)):
        for i, x in p[_word(a, b)].items():
            m[i, j] = x
    return m


def _table(x, y):
    n, m = x.nrows(), x.ncols()
    return fmpq_mat([[x[i, j]*y[a, b] for j, b in product(range(m), repeat=2)]
                     for i, a in product(range(n), repeat=2)])


def _equation(pencil, lifts, cofactor):
    """Products of a polar and a diagonal bilinear form on X times X."""
    forms = [_coeff(a) for a in pencil]
    u, p = _projection(forms, 2)
    v, q = _projection(forms, 4)
    left, right = _times(forms, u), _times(forms, v).transpose()
    # Replace the second argument by the cubic graph cofactor only in the lifts.
    values = {}
    for j, vec in enumerate(lifts.tolist()):
        mixed = [{} for _ in I]
        for a, b in product(I, repeat=2):
            if vec[4*a+b]:
                add(mixed[a], cofactor[b], fmpq(str(vec[4*a+b])))
        for i, h in enumerate(pencil):
            m = fmpq_mat(len(u), len(v))
            for c, d in product(I, repeat=2):
                if h[c, d]:
                    scale = fmpq(str(h[c, d]))
                    for a in I:
                        for w, x in mixed[a].items():
                            for l, r in p[_word((a,), (c,))].items():
                                for k, s in q[_word(w, (d,))].items():
                                    m[l, k] += scale*x*r*s
            values[i, j] = m

    cols = []
    for a, b in product(range(3), repeat=2):
        x = values[int(a == 2), int(b == 2)]
        y = values[int(a != 0), int(b != 0)]
        image = left*_table(x, y)*right
        cols.append({k: v for k, v in enumerate(image.entries()) if v})
    line, = _syzygies(cols, left.nrows()*right.ncols())
    # Evaluation (s,t) determines the pencil member (t,-s).
    swap = Matrix([[0, 0, 1], [0, -1, 0], [1, 0, 0]])
    equation = swap*Matrix(3, 3, line)*swap
    return equation/next(x for x in equation if x)


def _numbers(a):
    return [[str(x) for x in row] for row in a.tolist()]


@dataclass
class Stable:
    left: list
    right: list
    graph: Matrix
    quotient: Matrix
    extension: Matrix | None
    four_torsion: bool
    equation: Matrix
    operators: tuple

    @property
    def opposite_rank(self):
        return 6 if self.extension is not None else 8

    @property
    def parameters(self):
        values = parameters(self.equation)
        if (6 if not values.v else 8) != self.opposite_rank or values.killed_by_four != self.four_torsion:
            raise ArithmeticError('Inconsistent graph, Hilbert value and marked Jacobian')
        return values

    def record(self):
        return dict(stable_pure_square=True, opposite_rank=self.opposite_rank,
                    mark_killed_by_four=self.four_torsion,
                    left_pencil=[_numbers(a) for a in self.left],
                    right_pencil=[_numbers(a) for a in self.right],
                    graph=_numbers(self.graph), quotient_lifts=_numbers(self.quotient),
                    equation=_numbers(self.equation), marked_jacobian=self.parameters.record(),
                    graph_pullback=_numbers(self.extension) if self.extension is not None else None)


def recognize(rows):
    if rows.shape != (6, 16) or not all(x.is_Rational for x in rows) or rows.rank() != 6:
        raise ValueError('Expected a rational matrix of size 6 by 16 and rank 6')
    rel = [sparse(r) for r in rows.tolist()]
    left, curve, d = _side(rel)
    right, _, e = _side([{4*(i % 4)+i//4: v for i, v in r.items()} for r in rel])
    graph, cofactor = _graph(rel, curve)
    if graph.rows != 8 or d != e or d not in (20, 21):
        raise ArithmeticError('Inconsistent dimensions of a stable graph')
    lifts, operators = _diagonal(graph, rows, left)
    equation = _equation(left, lifts, cofactor)
    extension = _linear_graph(graph)
    if equation.rank() != (2 if extension is not None else 3):
        raise ArithmeticError('Mismatch between graph extension and coefficient rank')
    return Stable(left, right, graph, lifts, extension, d == 21, equation, operators)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file', type=Path)
    args = parser.parse_args()
    try:
        answer = recognize(load_rows(args.file)).record()
    except Outside as exc:
        answer = dict(stable_pure_square=False, failed_test=str(exc))
    except (OSError, KeyError, ValueError, TypeError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(answer))


if __name__ == '__main__':
    main()
