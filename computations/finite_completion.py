"""Geometric AS recognition and recovery from a finite unmarked edge over QQ.

The input has six independent rows in positions 12. Output tensors are in
order 0123, with each entry reduced modulo a monic irreducible polynomial.
An infinite point scheme falls outside this command's input class.
"""
from __future__ import annotations

import argparse
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

from flint import fmpq, fmpq_poly, nmod_poly
import sympy as sp

from edge_field import I, Linear, edges_of, exact, pointed, rotate
from edge_sites import load_rows, pair, section, support
from finite_rank_recognition import recognize
from residue_center import _Residue, directions, np


def gram(rows):
    """Dimension and, for a nonsingular line, a tensor with this edge in 01."""
    r = rows.T
    pairs = list(combinations_with_replacement(range(6), 2))
    minors = []
    for (i, k), (j, l) in product(combinations(I, 2), repeat=2):
        z = r[4*i+j, :].T*r[4*k+l, :]-r[4*i+l, :].T*r[4*k+j, :]
        minors.append([z[a, b]+(z[b, a] if a != b else 0) for a, b in pairs])
    null = sp.Matrix(minors).nullspace()
    if len(null) != 1:
        return len(null), None
    g = sp.zeros(6)
    for (i, j), x in zip(pairs, null[0]):
        g[i, j] = g[j, i] = x
    return 1, r*g*r.T if g.det() else None


def residue_value(x, p, r):
    """Evaluate a reduced Q-polynomial at r modulo p, checking all denominators."""
    den = int(x.denom())
    if den % p == 0:
        raise ZeroDivisionError
    y = 0
    for c in reversed(x.numer().coeffs()):
        y = (y*r+int(c)) % p
    return (y*pow(den, -1, p)) % p


def places(q, bound=12):
    p = 65521
    for _ in range(bound):
        if int(q.denom()) % p:
            g = nmod_poly([int(c) % p for c in q.numer()], p)
            for a, e in sorted((int(x), int(i)) for x, i in g.roots()):
                if e == 1:
                    yield p, a
        p = int(sp.prevprime(p))


def rank_rejection(rows, first, second, q):
    """A nonzero 48-minor at a degree-one place obstructs a fixed-mark completion."""
    if np is None:
        return None
    for p, r in places(q):
        try:
            bases = [[int(x.p)*pow(int(x.q), -1, p) % p for x in row] for row in rows.tolist()]
            x, y = [np.array([residue_value(t, p, r) for t in v], dtype=np.int64)
                    for v in (first, second)]
        except (ValueError, ZeroDivisionError):
            continue
        fld = _Residue(p)
        rel = np.array(bases, dtype=np.int64).T
        if fld.matrix(rel).rank() != 6:
            continue

        def kernel(matrix):
            m, n = fld.matrix(matrix % p).nullspace()
            return np.array(m.tolist(), dtype=np.int64)[:, :n]

        eye = np.eye(4, dtype=np.int64)
        a = kernel(np.kron(x, eye) @ rel)
        b = kernel(np.kron(eye, y) @ rel)
        if a.shape[1] != 3 or b.shape[1] != 3:
            continue
        u = ((rel @ a) % p).reshape(4, 12)
        vt = ((rel @ b) % p).T.reshape(12, 4).T
        left = kernel(vt).T
        right = kernel(u).T
        if len(left) != 9 or len(right) != 9:
            continue
        ident = np.eye(3, dtype=np.int64)
        inclusion = np.kron(np.kron(ident, rel), ident)
        phi = (np.kron(left, right) % p) @ inclusion
        if fld.matrix(phi % p).rank() == 48:
            return p, r
    return None


def _center_certificate(top, field, edges):
    """Try a residue certificate only after the exact adjacent ranks are known."""
    if np is None or edges is None:
        return None
    for p, r in places(field.q):
        try:
            w = [residue_value(x, p, r) for x in top]
        except ZeroDivisionError:
            continue
        matrix = np.array(w, dtype=np.int64).reshape((4,)*4)
        residue = _Residue(p)
        reduced_edges = residue.edges(matrix)
        if reduced_edges is None:
            continue
        center = residue.center(reduced_edges)
        if center is None:
            continue
        for a in directions():
            if residue.cut(reduced_edges, center, a):
                return p, r, a
    return None


def check_edge(field, edges, rows):
    """The reconstructed cut in 12 must equal the six input relations."""
    basis = [{j: fmpq_poly(fmpq(str(x))) for j, x in enumerate(row) if x}
             for row in rows.tolist()]
    return len(field.echelon(basis+edges[1])) == 6


def _numbers(poly, size):
    return [str(poly[i]) for i in range(size)]


def complete(rows, *, window=False, use_places=True):
    """Decide AS completion on the finite locus, without any specified point."""
    s = section(rows, finite_only=True)
    if s is None:
        return dict(finite=False, geometric_as=None)
    dimension, w = gram(rows)
    result = dict(finite=True, geometric_as=False, alternation_rank=21-dimension)

    def positive(top, modulus, memberships):
        result.update(geometric_as=True, memberships=memberships,
                      modulus=_numbers(modulus, modulus.degree()+1))
        if window:
            result['tensor'] = [_numbers(x, modulus.degree()) for x in top]
        return result

    if dimension:
        if w is None:
            result['test'] = 'singular-gram-kernel'
            return result
        result['test'] = 'bisymmetric'
        memberships = recognize(w)
        if not isinstance(memberships, list) or not memberships:
            return result
        # Move the 01 edge into 12. Equality is checked over the input field.
        q = fmpq_poly([0, 1])
        field = Linear(q)
        top = [fmpq_poly(fmpq(str(x))) for x in w]
        for _ in range(3):
            top = rotate(top)
        edges = edges_of(top, field)
        if edges is None or not check_edge(field, edges, rows):
            raise ArithmeticError('Incorrect position for the Gram reconstruction')
        return positive(top, q, memberships)

    data = support(s)
    factors = data.factors()
    q, e = factors[0]
    first, second = pair(rows, data, q)
    result.update(point_modulus=_numbers(q, q.degree()+1), local_length=e)
    if use_places:
        rejection = rank_rejection(rows, first, second, q)
        if rejection is not None:
            result.update(test='rank-48', prime=rejection[0], root=rejection[1])
            return result
    field = Linear(q)
    top = pointed(rows, first, second, field)
    if top is None:
        result['test'] = 'fixed-mark'
        return result
    edges = edges_of(top, field)
    if edges is None or not check_edge(field, edges, rows):
        result['test'] = 'adjacent-cuts'
        return result
    if use_places:
        certificate = _center_certificate(top, field, edges)
        if certificate is not None:
            p, r, direction = certificate
            result.update(test='residue-center', prime=p, root=r, direction=list(direction))
            return positive(top, q, ['W'])
    result['test'] = 'exact-center'
    direction = exact(top, field, edges)
    if direction is None:
        return result
    result['direction'] = list(direction)
    return positive(top, q, ['W'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file', type=Path)
    parser.add_argument('--window', action='store_true', help='include the recovered four-tensor')
    parser.add_argument('--exact', action='store_true', help='skip both residue shortcuts')
    args = parser.parse_args()
    try:
        rows = load_rows(args.file)
        result = complete(rows, window=args.window, use_places=not args.exact)
    except (ValueError, TypeError, KeyError, OSError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
