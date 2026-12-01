#!/usr/bin/env python3
"""Locate a first Serre-purity obstruction in the explicit binary specimen.

2026-12-01 / v1. This is a calibration on an already known non-AS family,
not recognition of a new branch. The rational 6-by-4 matrix is the specimen
in computations/verify_binary_linear_complex.py and the construction in
sections/binary_linear_complex.tex.

Uses the existing CutExt, PathRow, and exact rank implementation.
It does not replace them with a second Ext implementation. All matrix
compositions are checked over Q. Finite-field ranks are lower bounds on
rational ranks; d^2=0 supplies matching upper bounds whenever those lower
bounds certify exactness. Any remaining rank is computed directly over Q.
An ordinary tensor row is used for the
next derived iterate only after every component of the preceding iterate
has been proved pure. On an incomplete iteration or a first obstruction,
the script stops without asserting purity of a subsequent derived iterate.

In a full checkout:
    python scripts/check_binary_serre_obstruction.py
For a sparse checkout, --module-dir may name a scratch directory containing
unchanged copies of two_window_ext.py, general_cut_tor.py,
frobenius_tensor.py, and verify_quartic_obstruction.py.
"""

import argparse
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import sys
import time

import sympy as sp


def binary_tensor():
    """Exact tensor w(q,(p,a),q',D)=D((pq+aL(q))*q')."""
    lift = sp.Matrix(6, 4, [
        sp.Rational(808, 243), sp.Rational(22111, 729),
        sp.Rational(5344, 729), sp.Rational(10933, 729),
        sp.Rational(-4613, 243), -1, -9, 5,
        sp.Rational(-1543, 81), -10, 6, 0,
        sp.Rational(-50, 27), -4, 4, 5,
        sp.Rational(23, 9), 7, 1, 9,
        sp.Rational(-5, 3), -6, 7, -2,
    ])
    plucker = sp.zeros(9, 6)
    for column, (i, j) in enumerate(combinations(range(4), 2)):
        for h in range(6):
            plucker[h + i, column] += lift[h, j]
            plucker[h + j, column] -= lift[h, i]
    omega = sp.Matrix([1, 2, -3, 1, 2, 1])
    assert plucker.rank() == 5 and plucker * omega == sp.zeros(9, 1)
    assert omega[0] * omega[5] - omega[1] * omega[4] + omega[2] * omega[3] != 0
    octavics = sp.Matrix.hstack(*plucker.T.nullspace())
    assert octavics.shape == (9, 4)
    hankels = [sp.Matrix(6, 4, lambda i, j: octavics[i + j, h]) for h in range(4)]
    maps = [sp.Matrix(6, 4, lambda i, j: int(i == j + k)) for k in range(3)] + [lift]
    matrix = sp.Matrix(16, 16, lambda u, v:
                       (maps[u % 4][:, u // 4].T * hankels[v % 4][:, v // 4])[0])
    return {16 * u + v: Fraction(matrix[u, v])
            for u in range(16) for v in range(16) if matrix[u, v]}



def certified_ranks(dimensions, maps, *, rational_only=False):
    """Exact Q ranks, reusing the same elimination with finite-field input.

    If rank(d_{p-1}) is known, d_p*d_{p-1}=0 gives
    rank(d_p) <= dim(C^p)-rank(d_{p-1}). Equality with a modular
    lower bound therefore proves the rational rank. A modular
    deficiency is never used as an upper bound or a non-AS verdict.
    """
    from verify_quartic_obstruction import exact_rank

    if rational_only:
        return [exact_rank(matrix) for matrix in maps], 'rational elimination'
    lower = [0, 0, 0]
    used_primes = []
    for prime in (1009, 1013):
        domain = sp.GF(prime)
        cache = {}

        def reduce(value):
            value = Fraction(value)
            if value not in cache:
                if value.denominator % prime == 0:
                    raise ZeroDivisionError
                cache[value] = domain(value.numerator * pow(value.denominator, -1, prime))
            return cache[value]

        try:
            ranks = [exact_rank(
                {row: reduce(value) for row, value in column.items()}
                for column in matrix
            ) for matrix in maps]
        except ZeroDivisionError:
            continue
        used_primes.append(prime)
        lower = [max(a, b) for a, b in zip(lower, ranks)]
        if all(dimensions[p] == ([0] + lower)[p] + lower[p] for p in range(3)):
            return lower, f'Q ranks certified by mod {used_primes} and d^2=0'
        print(f'  mod {prime} ranks {ranks}; these lower bounds do not certify exactness.',
              flush=True)
    result = []
    for p, matrix in enumerate(maps):
        upper = dimensions[p] - (result[p - 1] if p else 0)
        if lower[p] != upper:
            print(f'  Computing differential {p} rank directly over Q '
                  f'(modular lower bound {lower[p]}, complex upper bound {upper}).',
                  flush=True)
        result.append(lower[p] if lower[p] == upper else exact_rank(matrix))
    return result, f'Q elimination where modular bounds {used_primes} do not suffice'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--module-dir', type=Path,
                        default=Path(__file__).resolve().parents[1] / 'computations')
    parser.add_argument('--max-return', type=int, default=1)
    parser.add_argument('--max-degree', type=int, default=7,
                        help='Largest path degree to inspect; an incomplete iterate is not certified.')
    parser.add_argument('--rational-only', action='store_true',
                        help='Use direct rational elimination for every rank, without modular lower bounds.')
    args = parser.parse_args()
    if args.max_return < 1 or args.max_degree < 1:
        parser.error('Both bounds must be positive.')
    sys.path.insert(0, str(args.module_dir.resolve()))
    from frobenius_tensor import flatten, reconstructed_windows
    from two_window_ext import CutExt, PathRow, add_scaled

    started = time.monotonic()
    tensor = binary_tensor()
    assert [flatten(tensor, pair) for pair in ((0, 1), (1, 2), (2, 3), (3, 0))] == [6] * 4
    assert flatten(tensor, (0, 2)) == 10
    windows = reconstructed_windows(tensor)

    def reverse_pairs(window):
        return [{(b, a): value for (a, b), value in relation.items()} for relation in window]

    # CutExt uses forward arrows in B. For B=End_A(sum S_i[i]), reverse
    # the order of the original two relation windows and both letters.
    cut = CutExt(reverse_pairs(windows[1]), reverse_pairs(windows[0]))
    for start in range(4):
        for length in range(4 - start):
            frame, _ = cut.frame('path', start, length)
            assert len(frame) == (1, 4, 10, 20)[length]
            dual_frame, _ = cut.frame('dual', start, length)
            assert len(dual_frame) == (1, 4, 6, 4)[length]
    print('PASS input: adjacent ranks (6,6,6,6), opposite rank 10, standard cut Cartan.', flush=True)

    rows = {}
    completed_pure_iterates = 0
    for iteration in range(1, args.max_return + 1):
        # This condition is checked before any next-step tensor row is
        # interpreted as a previous derived iterate.
        assert completed_pure_iterates == iteration - 1
        checked_components = 0
        for degree in range(4 * iteration - 3, min(4 * iteration + 3, args.max_degree) + 1):
            failures = []
            for start in range(4):
                endpoint = degree - 4 * iteration + start
                if not 0 <= endpoint < 4:
                    continue
                offset = 4 * (iteration - 1) - start
                # Only the input module is needed. Constructing quotient
                # paths at the output degree before computing Ext would
                # repeat a much larger elimination unnecessarily.
                length = max(0, offset + 3)
                if start not in rows or len(rows[start].dims) <= length:
                    # PathRow computes ordinary quotient spaces. Purity of
                    # all previous iterates, checked above, is what licenses
                    # their use as the present Ext input.
                    rows[start] = PathRow(cut.windows, start, length)
                row = rows[start]
                dimensions, maps = cut.complex(row, offset, endpoint)
                print(f'CHECK F^{iteration}: start={start}, endpoint={endpoint}, '
                      f'path_degree={degree}, terms={dimensions}.', flush=True)
                for first, second in zip(maps, maps[1:]):
                    for column in first:
                        total = {}
                        for index, coefficient in column.items():
                            add_scaled(total, second[index], coefficient)
                        assert not total
                internal_ranks, method = certified_ranks(dimensions, maps, rational_only=args.rational_only)
                ranks = [0, *internal_ranks, 0]
                ext = tuple(dim - ranks[p] - ranks[p + 1]
                            for p, dim in enumerate(dimensions))
                assert min(ext) >= 0
                if degree < len(row.dims):
                    assert ext[3] == row.dimension(degree)
                checked_components += 1
                print(f'F^{iteration}: start={start}, endpoint={endpoint}, path_degree={degree}; '
                      f'terms={dimensions}, ranks={ranks[1:4]}, Ext={ext}; '
                      f'{method}; {time.monotonic() - started:.2f}s', flush=True)
                if any(ext[:3]):
                    failures.append((start, endpoint, ext))
            if failures:
                print(f'FIRST IMPURE ITERATE: F^{iteration}(B). '
                      f'First failing path degree in this iterate: {degree}.', flush=True)
                print(f'Nonzero low-Ext components at this degree: {failures}', flush=True)
                print('STOP: no subsequent ordinary tensor row is called a pure derived iterate.', flush=True)
                return
        if checked_components != 16:
            print(f'INCOMPLETE: only {checked_components}/16 components of F^{iteration}(B) checked. '
                  'No purity claim for this iterate or a later one.', flush=True)
            return
        completed_pure_iterates = iteration
        print(f'PURE ITERATE CONFIRMED: F^{iteration}(B), all sixteen components over Q.', flush=True)
    print(f'BOUND REACHED: F^0(B),...,F^{completed_pure_iterates}(B) are pure; '
          'no statement about later iterates.', flush=True)


if __name__ == '__main__':
    main()
