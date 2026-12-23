"""Rational two-frame and graded comparisons at the extra simple point b=1."""
from __future__ import annotations

import argparse
from itertools import combinations_with_replacement as multisets
import json

import sympy as sp
from sympy import Matrix, kronecker_product as kron

from indexed_comparison import primitive
from split_forms import identify
from split_graded import I4, N, datum, kernel, relations
from split_inverse import load_edge, require


UNITS = [I4[:, i]*I4[:, j].T for i in range(4) for j in range(4)]
PAIRS = list(multisets(range(4), 2))
TRIPLES = list(multisets(range(4), 3))


def _square(x):
    return bool(sp.sqrt(x).is_Rational)


def _col(m):
    return m.reshape(len(m), 1)


def _matrix(v):
    return v.reshape(4, 4)


def _coordinates(basis, vectors):
    rows = list(basis.T.rref()[1])
    result = basis[rows, :].inv()*vectors[rows, :]
    assert vectors == basis*result
    return result


def _tensor(forms, c):
    return sum((c[i, j]*kron(forms[i], forms[j]) for i in range(4)
                for j in range(4) if c[i, j]), sp.zeros(16))


def _cubic_constraints(r, s, forms):
    dual = kernel(s.T).T
    q = []
    for i, j in PAIRS:
        term = kron(forms[i], forms[j])
        if i != j:
            term += kron(forms[j], forms[i])
        q.append(_col(dual*term*r))
    quadrics = Matrix.hstack(*q)
    blocks = []
    for k in range(4):
        block = sp.zeros(60, len(TRIPLES))
        for i, pair in enumerate(PAIRS):
            block[:, TRIPLES.index(tuple(sorted(pair+(k,))))] = q[i]
        blocks.append(block)
    return quadrics, Matrix.vstack(*blocks)


def _contract(cubic_kernel):
    matrices = []
    for k in range(4):
        for v in cubic_kernel.columnspace():
            matrices.append(Matrix(4, 4, lambda i, j: v[TRIPLES.index(tuple(sorted((i, j, k))))]))
    cols = Matrix.hstack(*map(_col, matrices))
    return [matrices[i] for i in cols.rref()[1]]


def _diagonal(symmetric):
    constraints = Matrix.hstack(*[
        _col(Matrix.vstack(*[x*c-c*x.T for c in symmetric])) for x in UNITS])
    return kernel(constraints)


def _transport(r, s, u, v):
    """Coordinates on the intertwiners, action of v and span of the four squares."""
    basis = kernel(Matrix.hstack(*[_col(x*u-v*x) for x in UNITS]))
    assert basis.shape == (16, 4)
    forms = [_matrix(basis[:, i]) for i in range(4)]
    action = _coordinates(basis, Matrix.hstack(*[_col(v*x) for x in forms]))
    _, cubics = _cubic_constraints(r, s, forms)
    cubic_kernel = kernel(cubics)
    assert cubic_kernel.shape == (20, 4)
    symmetric = _contract(cubic_kernel)
    assert len(symmetric) == 4
    return basis, action, forms, symmetric


def _involution(action, symmetric):
    algebra = _diagonal(symmetric)
    assert algebra.shape == (16, 4)
    endos = [_matrix(algebra[:, i]) for i in range(4)]
    coeff = kernel(Matrix.hstack(*[_col(action*x+x*action) for x in endos]))
    assert coeff.cols == 1
    h = _matrix(algebra*coeff)
    d = (h*h)[0]
    assert d and h*h == d*I4
    return h, d, endos


def _line_test(endos, space):
    for x in endos:
        z = _coordinates(space, x*space)
        z -= sp.eye(2)*(z.trace()/2)
        if not z.is_zero_matrix:
            c = -z.det()
            assert c and z*z == c*sp.eye(2)
            if not _square(c):
                return c, None
            return c, space*kernel(z-sp.sqrt(c)*sp.eye(2))
    raise AssertionError('Algebra does not separate the two eigendirections')


def _second(r, s, first):
    dual = kernel(s.T).T
    equations = Matrix.hstack(*[_col(dual*kron(first, y)*r) for y in UNITS])
    solve = kernel(equations)
    assert solve.cols == 1
    second = _matrix(solve)
    assert second.det() and (dual*kron(first, second)*r).is_zero_matrix
    return second


def _other(r, u, j):
    """The other geometric graded type, with the same character and first frame."""
    ref = relations(datum('eighth', j, 1, 0))
    other = relations(datum('eighth', 2-j, 1, 0))
    dual = kernel(other.T).T
    _, _, forms, symmetric = _transport(r, ref, u, N)
    result = kernel(Matrix.vstack(*[dual*_tensor(forms, c) for c in symmetric]))
    assert result.shape == (16, 6)
    return result


def _label(mat):
    return list(primitive(mat))


def compare_eighth(r, s, *, matrices=False):
    """Decide isomorphisms and optionally give the two projective frame matrices."""
    a, _, u = identify(r)
    b, _, v = identify(s)
    require(a[0] == b[0] == 'eighth', 'Expected two ordinary extra simple inputs at b=1')
    source = r if a == b else _other(r, u, a[1])
    basis, action, _, symmetric = _transport(source, s, u, v)
    h, d, algebra = _involution(action, symmetric)
    result = dict(fixed_relations=[a[1], b[1]], geometric_indexed_isomorphism=True,
                  geometric_graded_isomorphism=a == b, indexed_square=str(d),
                  rational_indexed_isomorphism=_square(d), rational_graded_isomorphism=False)
    if not _square(d):
        return result
    pair = kernel(h-sp.sqrt(d)*I4)
    assert pair.shape == (4, 2)
    if a == b:
        c, line = _line_test(algebra, pair)
        result['graded_square'] = str(c)
        if line is not None:
            result['rational_graded_isomorphism'] = True
            first = _matrix(basis*line)
            assert first.det() and (kernel(s.T).T*kron(first, first)*r).is_zero_matrix
            if matrices:
                result['graded_frame'] = _label(first)
                result['indexed_frames'] = [_label(first)]*2
            return result
    if matrices:
        plane = basis*pair
        for i in range(5):
            first = _matrix(plane[:, 0]+i*plane[:, 1])
            if first.det():
                result['indexed_frames'] = [_label(first), _label(_second(r, s, first))]
                return result
        raise AssertionError('Missing invertible member of a two-dimensional space')
    return result


def _separator(algebra):
    for t in range(19):
        x = sum((t**i*m for i, m in enumerate(algebra)), sp.zeros(4))
        poly = x.charpoly().as_poly()
        if poly.is_sqf:
            return x, poly
    else:
        raise AssertionError('No separating element')


def character(r):
    """Return p and q in ascending order: sigma(x) = q^chi(sigma)(x) on roots of p."""
    label, _, u = identify(r)
    require(label[0] == 'eighth', 'Expected an ordinary extra simple input at b=1')
    j = label[1]
    s = relations(datum('eighth', j, 1, 0))
    _, action, _, symmetric = _transport(r, s, u, N)
    h, d, algebra = _involution(action, symmetric)
    x, poly = _separator(algebra)
    powers = Matrix.hstack(*[_col(x**i) for i in range(4)])
    # The compare-to-reference convention is c_sigma = f (sigma f)^(-1).
    # Thus sigma sends the eigenvalue at f to the one at N^(-chi) f.
    q = _coordinates(powers, _col(action*x*action.inv()))
    assert action*h == -h*action
    return dict(fixed_relations=j, indexed_square=str(d),
                polynomial=list(map(str, reversed(poly.all_coeffs()))),
                generator=list(map(str, q)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source')
    parser.add_argument('target', nargs='?')
    parser.add_argument('--matrices', action='store_true')
    args = parser.parse_args()
    if args.matrices and not args.target:
        parser.error('Two inputs are required for comparison matrices')
    try:
        r = load_edge(args.source)
        result = (compare_eighth(r, load_edge(args.target), matrices=args.matrices)
                  if args.target else character(r))
        print(json.dumps(result))
    except (ValueError, TypeError, ZeroDivisionError, OSError) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
