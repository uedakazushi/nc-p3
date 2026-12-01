#!/usr/bin/env python3
"""Certify the start-3 row of the second inverse Serre iterate over Q.

2026-12-01 / v1. This bounded continuation of
check_binary_serre_obstruction.py reuses CutExt and PathRow unchanged.
It treats only start=3 of F^2(B), not the other twelve components.
Its interpretation as a derived iterate uses the previously established
purity of all sixteen components of F(B); the default run does not repeat
that first-iterate calculation.

The path module and its two quadratic relations are constructed/checked
over Q. Proposition prop:two-window-ext-complex in
sections/two_window_ext.tex supplies d^2=0 and the Ext interpretation.
The differential ranks are then certified over Q by modular lower bounds
whose sums saturate the complex upper bounds. A deficient modular rank
raises an error; it is NEVER called a characteristic-zero obstruction.
Use --verify-compositions to expand both products over Q as an additional,
much slower implementation check.

Dependencies: the repository's SymPy dependency and NumPy (also listed in
requirements-symbolic.txt). Default peak dense-matrix storage is about
101 MB (4500 * 2800 * 8 bytes), plus rational sparse matrices and temporary
NumPy blocks. No path quotient beyond degree four is constructed.

    python scripts/check_binary_second_serre.py
"""

import argparse
from fractions import Fraction
from pathlib import Path
import sys
import time

import numpy as np

from check_binary_serre_obstruction import binary_tensor


def modular_rank(columns, nrows, prime):
    """Rank over F_p using exact int64 arithmetic, not floating point.

    Rows of this temporary matrix are the input columns. With p <= 32749,
    each multiplication and subtraction stays well within int64 bounds.
    A denominator divisible by p is rejected before using the result.
    """
    matrix = np.zeros((len(columns), nrows), dtype=np.int64)
    cache = {}
    for i, column in enumerate(columns):
        for j, value in column.items():
            value = Fraction(value)
            if value not in cache:
                if value.denominator % prime == 0:
                    raise ValueError(f"bad reduction denominator at p={prime}")
                cache[value] = (value.numerator % prime
                                * pow(value.denominator, -1, prime)) % prime
            matrix[i, j] = cache[value]
    rank = 0
    for j in range(nrows):
        candidates = np.flatnonzero(matrix[rank:, j])
        if not len(candidates):
            continue
        pivot = rank + int(candidates[0])
        if pivot != rank:
            matrix[[rank, pivot]] = matrix[[pivot, rank]]
        matrix[rank, j:] = (matrix[rank, j:]
                            * pow(int(matrix[rank, j]), -1, prime)) % prime
        targets = np.flatnonzero(matrix[rank + 1:, j]) + rank + 1
        for first in range(0, len(targets), 128):
            batch = targets[first:first + 128]
            matrix[batch, j:] = (matrix[batch, j:]
                                 - matrix[batch, j, None] * matrix[rank, j:]) % prime
        rank += 1
        if rank == min(matrix.shape):
            break
    return rank


def verify_module_relations(cut, row, offset, add_scaled):
    """Check M's defining B-relations exactly, in every input basis vector."""
    count = 0
    for vertex in (0, 1):
        degree = offset + vertex
        for b in range(row.dimension(degree)):
            for relation in cut.windows[vertex]:
                total = {}
                for (x, y), coefficient in relation.items():
                    for middle, left in row.arrows[degree][4 * b + x].items():
                        add_scaled(total, row.arrows[degree + 1][4 * middle + y],
                                   coefficient * left)
                assert not total, (vertex, b, relation, total)
                count += 1
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prime', type=int, default=1009)
    parser.add_argument('--verify-compositions', action='store_true')
    args = parser.parse_args()
    import sympy as sp
    if not 2 <= args.prime <= 32749 or not sp.isprime(args.prime):
        parser.error('--prime must be a prime between 2 and 32749')
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / 'computations'))
    from frobenius_tensor import flatten, reconstructed_windows
    from two_window_ext import CutExt, PathRow, add_scaled

    started = time.monotonic()
    tensor = binary_tensor()
    assert [flatten(tensor, pair) for pair in
            ((0, 1), (1, 2), (2, 3), (3, 0))] == [6] * 4
    assert flatten(tensor, (0, 2)) == 10
    windows = reconstructed_windows(tensor)

    def reverse_pairs(window):
        return [{(b, a): value for (a, b), value in relation.items()}
                for relation in window]

    cut = CutExt(reverse_pairs(windows[1]), reverse_pairs(windows[0]))
    for start in range(4):
        for length in range(4 - start):
            assert len(cut.frame('path', start, length)[0]) == (1, 4, 10, 20)[length]
            assert len(cut.frame('dual', start, length)[0]) == (1, 4, 6, 4)[length]

    # F(B)'s start-3 summand has vertices equal to path degrees 1,2,3,4.
    # This is the ordinary row whose derived interpretation depends on the
    # independently completed all-components first-iterate certificate.
    row = PathRow(cut.windows, 3, 4)
    assert row.dims == [1, 4, 10, 20, 35]
    checked = verify_module_relations(cut, row, 1, add_scaled)
    assert checked == 84
    print(f'PASS: rational input module dimensions (4,10,20,35); '
          f'{checked} basis relation checks over Q.', flush=True)
    print('d^2=0 and the Ext interpretation follow from '
          'prop:two-window-ext-complex; '
          + ('also expanding both matrix products over Q.'
             if args.verify_compositions else 'full matrix products not expanded.'),
          flush=True)

    expected_terms = [(4, 40, 120, 140), (26, 240, 690, 560),
                      (100, 860, 2040, 1400), (295, 2160, 4500, 2800)]
    expected_ranks = [(4, 36, 84), (26, 214, 476),
                      (100, 760, 1280), (295, 1865, 2635)]
    expected_last = [56, 84, 120, 165]
    for endpoint in range(4):
        dimensions, maps = cut.complex(row, 1, endpoint)
        assert tuple(dimensions) == expected_terms[endpoint]
        if args.verify_compositions:
            for first, second in zip(maps, maps[1:]):
                for column in first:
                    total = {}
                    for index, coefficient in column.items():
                        add_scaled(total, second[index], coefficient)
                    assert not total
        ranks = [modular_rank(matrix, dimensions[p + 1], args.prime)
                 for p, matrix in enumerate(maps)]
        # rank_Q >= rank_Fp, and the exact complex gives the reverse
        # inequalities inductively when these sums saturate dimensions.
        if any(dimensions[p] != ([0] + ranks)[p] + ranks[p]
               for p in range(3)):
            raise RuntimeError(f'modular lower ranks {ranks} at endpoint {endpoint} '
                               'do not certify Q-purity; no obstruction inferred')
        assert tuple(ranks) == expected_ranks[endpoint]
        ext = [dimensions[p] - ([0] + ranks)[p] - (ranks + [0])[p]
               for p in range(4)]
        assert ext == [0, 0, 0, expected_last[endpoint]]
        print(f'Q-CERTIFIED F^2 start=3 endpoint={endpoint} '
              f'path_degree={5 + endpoint}: terms={dimensions}, '
              f'ranks={ranks}, Ext={ext}; mod {args.prime}; '
              f'{time.monotonic() - started:.2f}s', flush=True)
    print('BOUND: all four endpoint components of F^2(e_3 B) are pure. '
          'The other three start summands of F^2(B) have not been tested by this script. '
          'No statement about F^2(B) as a whole or a later iterate.', flush=True)


if __name__ == '__main__':
    main()
