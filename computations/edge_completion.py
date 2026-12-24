"""Geometric AS recognition for any ordered rational six-plane.

In the recovered tensor the input occupies positions 1 and 2. For finite
edges the answer also contains all component memberships. Positive-dimensional
edges may require Singular and an algebraic point, both handled internally.
"""
from __future__ import annotations

import argparse
from itertools import combinations, permutations, product
import json
from pathlib import Path

from flint import fmpq, fmpq_poly

from edge_field import I, ZERO, Linear, edges_of, pointed, sparse
from edge_outer import minimal_window
from edge_sites import LowEvaluationRank, load_rows, pair, section, support
from edge_transport import Outside
from finite_completion import _numbers, check_edge, complete as finite
from finite_rank_recognition import monomials
from homogeneous_transport import successor, trials


def graph(edge, field):
    """Rank of the forward cubic coefficient matrix over the point field."""
    matrix = [[[(i, row[4*i+j]) for i in I if 4*i+j in row] for j in I] for row in edge]
    ix = {w: i for i, w in enumerate(monomials(3))}

    def cubics():
        for rows, cols in product(combinations(range(6), 3), combinations(I, 3)):
            coeff = [ZERO]*20
            for a, b, c in permutations(cols):
                sign = (-1)**((a > b)+(a > c)+(b > c))
                terms = [matrix[i][j] for i, j in zip(rows, (a, b, c))]
                for (x, u), (y, v), (z, w) in product(*terms):
                    k = ix[tuple(sorted((x, y, z)))]
                    coeff[k] = coeff[k]+sign*u*v*w
            yield sparse([x % field.q for x in coeff])

    return len(field.echelon(cubics())) == 20


def _reconstruct(rows, first, second, field, use_places, try_fixed):
    if try_fixed:
        top = pointed(rows, first, second, field)
        if top is not None:
            return first, top, dict(test='fixed')
    if use_places:
        for x, diagnostic in trials(rows, second, field):
            top = pointed(rows, x, second, field)
            if top is not None:
                return x, top, dict(test='lift', **diagnostic)
    x, n = successor(rows, second, field)
    top = pointed(rows, x, second, field)
    if top is None:
        raise Outside('two-mark kernel')
    return x, top, dict(test='homogeneous', layer=n)


def positive(rows, data, factor, *, window=False, use_places=True, try_fixed=True):
    """Precondition: data comes from a proper finite section of this infinite edge."""
    q, e = factor
    field = Linear(q)
    first, second = pair(rows, data, q)
    result = dict(finite=False, geometric_as=False, point_modulus=_numbers(q, field.degree+1),
                  local_length=e)
    try:
        x, top, method = _reconstruct(rows, first, second, field, use_places, try_fixed)
    except Outside as exc:
        result['failure'] = str(exc)
        return result
    # The rank-47 kernel for a genuine point pair is unique if any AS
    # completion exists. No modular computation alone can decide either sign.
    result.update(method)
    edges = edges_of(top, field)
    if edges is None or not check_edge(field, edges, rows):
        result['failure'] = 'adjacent cuts or wrong input edge'
        return result
    if not all(graph(edge, field) for edge in edges):
        result['failure'] = 'forward evaluation'
        return result
    result.update(geometric_as=True, modulus=result['point_modulus'],
                  successor_first=[_numbers(t, field.degree) for t in x])
    if window:
        result['tensor'] = [_numbers(t, field.degree) for t in top]
    return result


def complete(rows, *, window=False, use_places=True):
    """Decide AS completion without a mark. Invalid input shape raises ValueError."""
    outcome = finite(rows, window=window, use_places=use_places)
    if outcome['finite']:
        return outcome
    try:
        data = support(section(rows))
    except LowEvaluationRank as exc:
        return dict(finite=False, geometric_as=False, failure=str(exc))
    return positive(rows, data, data.factors()[0], window=window, use_places=use_places)


def minimum(data, *, window=False):
    """Take a positive result with its point-field window and minimize the degree."""
    if not data['geometric_as'] or 'tensor' not in data:
        raise ValueError('Expected a geometric AS completion with its tensor')

    def entry(x):
        return fmpq_poly([fmpq(c) for c in x])

    field = Linear(entry(data['modulus']))
    top = [entry(x) for x in data['tensor']]
    out, tensor, info = minimal_window(field, top)
    info.update(degree=out.degree, modulus=_numbers(out.q, out.degree+1))
    if window:
        info['tensor'] = [_numbers(x, out.degree) for x in tensor]
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file', type=Path)
    parser.add_argument('--window', action='store_true', help='include the recovered top')
    parser.add_argument('--minimal', action='store_true',
                        help='compute the least completion degree, and a model with --window')
    parser.add_argument('--exact', action='store_true', help='disable all residue shortcuts')
    args = parser.parse_args()
    try:
        result = complete(load_rows(args.file), window=args.window or args.minimal,
                          use_places=not args.exact)
        if args.minimal and result['geometric_as']:
            result['minimum'] = minimum(result, window=args.window)
            if not args.window:
                del result['tensor']
    except (KeyError, OSError, ValueError, TypeError, ZeroDivisionError, RuntimeError) as exc:
        parser.error(str(exc))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
