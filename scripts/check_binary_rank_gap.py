#!/usr/bin/env python3
"""Verify a rational rank-upper certificate for start=2, endpoint=1 of F^2.

2026-12-02 / v1. The input is the fixed rational binary specimen. Its
reduced Ext complex has terms (40,300,700,560). The known lower ranks
(40,260,439) leave a single rational rank question. A vector in ker(d2)
supported outside 260 independent coordinate rows of im(d1) resolves it.

Default: reconstruct the exact rational matrices and verify the compact
primitive-integer certificate. --search regenerates the kernel by CRT/rational reconstruction;
no reconstructed vector is accepted until its product is exactly zero over Q.
A good prime with rank 440 instead certifies purity and stops the search.

    python scripts/check_binary_rank_gap.py
    python scripts/check_binary_rank_gap.py --search
"""

import argparse
from fractions import Fraction
from functools import reduce
import json
from math import gcd, isqrt, lcm
from pathlib import Path
import sys
import time

import numpy as np
import sympy as sp

from check_binary_serre_obstruction import binary_tensor
from check_binary_second_serre import modular_rank, verify_module_relations


def build_component():
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / 'computations'))
    from frobenius_tensor import reconstructed_windows
    from two_window_ext import CutExt, PathRow, add_scaled
    from head_reduced_ext import HeadReducedExt

    windows = reconstructed_windows(binary_tensor())
    reverse = lambda window: [{(b, a): value for (a, b), value in relation.items()}
                              for relation in window]
    cut = CutExt(reverse(windows[1]), reverse(windows[0]))
    reduced = HeadReducedExt(cut)
    reduced.verify()
    row = PathRow(cut.windows, 2, 5)
    assert row.dims == [1, 4, 10, 20, 35, 56]
    assert verify_module_relations(cut, row, 2, add_scaled) == 180
    previous_dimensions, previous_maps = reduced.complex(row, 2, 0)
    assert previous_dimensions == [10, 80, 210, 224]
    previous_ranks = [modular_rank(matrix, previous_dimensions[p + 1], 1009)
                      for p, matrix in enumerate(previous_maps)]
    assert previous_ranks == [10, 70, 140]
    assert all(previous_dimensions[p] == ([0] + previous_ranks)[p] + previous_ranks[p]
               for p in range(3))
    print('Q-CERTIFIED earlier component: start=2, endpoint=0, path degree=6; '
          'ranks=(10,70,140), Ext=(0,0,0,84).', flush=True)
    dimensions, maps = reduced.complex(row, 2, 1)
    assert dimensions == [40, 300, 700, 560]
    return dimensions, maps


def integer_rows(columns, nrows):
    """Primitive integral rows, obtained only by nonzero rational row scaling."""
    rows = [{} for _ in range(nrows)]
    for j, column in enumerate(columns):
        for i, value in column.items():
            rows[i][j] = Fraction(value)
    result = []
    for row in rows:
        denominator = 1
        for value in row.values():
            denominator = lcm(denominator, value.denominator)
        values = {j: value.numerator * (denominator // value.denominator)
                  for j, value in row.items()}
        divisor = reduce(gcd, (abs(value) for value in values.values()), 0)
        result.append({j: value // divisor for j, value in values.items()}
                      if divisor else {})
    return result


def dense_mod(rows, ncols, prime, selected_columns=None):
    if selected_columns is None:
        matrix = np.zeros((len(rows), ncols), dtype=np.int64)
        for i, row in enumerate(rows):
            for j, value in row.items():
                matrix[i, j] = value % prime
    else:
        indices = {column: j for j, column in enumerate(selected_columns)}
        matrix = np.zeros((len(rows), len(selected_columns)), dtype=np.int64)
        for i, row in enumerate(rows):
            for j, value in row.items():
                if j in indices:
                    matrix[i, indices[j]] = value % prime
    return matrix


def echelon(matrix, prime):
    """Exact modular row echelon form. p<2^30 makes int64 products safe."""
    assert 2 <= prime < 2 ** 30
    rank = 0
    pivots = []
    for column in range(matrix.shape[1]):
        candidates = np.flatnonzero(matrix[rank:, column])
        if not len(candidates):
            continue
        pivot = rank + int(candidates[0])
        if pivot != rank:
            matrix[[rank, pivot]] = matrix[[pivot, rank]]
        matrix[rank, column:] = (matrix[rank, column:]
                                 * pow(int(matrix[rank, column]), -1, prime)) % prime
        targets = np.flatnonzero(matrix[rank + 1:, column]) + rank + 1
        for first in range(0, len(targets), 128):
            batch = targets[first:first + 128]
            matrix[batch, column:] = (matrix[batch, column:]
                                      - matrix[batch, column, None]
                                      * matrix[rank, column:]) % prime
        pivots.append(column)
        rank += 1
        if rank == min(matrix.shape):
            break
    return matrix, pivots


def one_dimensional_kernel(matrix, pivots, prime):
    ncols = matrix.shape[1]
    assert len(pivots) == ncols - 1
    free = next(j for j in range(ncols) if j not in set(pivots))
    vector = [0] * ncols
    vector[free] = 1
    for i in range(len(pivots) - 1, -1, -1):
        column = pivots[i]
        # Python integers are intentional: a long int64 dot product could overflow.
        vector[column] = -sum(int(matrix[i, j]) * vector[j]
                              for j in range(column + 1, ncols)) % prime
    return vector, free


def rational_reconstruct(value, modulus):
    if value == 0:
        return Fraction(0)
    bound = isqrt(modulus // 2)
    r0, r1, t0, t1 = modulus, value, 0, 1
    while abs(r1) > bound:
        quotient = r0 // r1
        r0, r1 = r1, r0 - quotient * r1
        t0, t1 = t1, t0 - quotient * t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    if not 0 < t1 <= bound or gcd(abs(r1), t1) != 1:
        return None
    if (r1 - value * t1) % modulus:
        return None
    return Fraction(r1, t1)


def primitive_vector(vector):
    denominator = 1
    for value in vector.values():
        denominator = lcm(denominator, value.denominator)
    result = {j: value.numerator * (denominator // value.denominator)
              for j, value in vector.items() if value}
    divisor = reduce(gcd, (abs(value) for value in result.values()), 0)
    if divisor:
        result = {j: value // divisor for j, value in result.items()}
        if result[min(result)] < 0:
            result = {j: -value for j, value in result.items()}
    return result


def exact_kernel(rows, vector):
    integral = primitive_vector(vector)
    return bool(integral) and all(sum(value * integral.get(j, 0)
                                       for j, value in row.items()) == 0 for row in rows)


def verify_certificate(dimensions, maps, certificate, *, prepared=None):
    assert dimensions == certificate['dimensions'] == [40, 300, 700, 560]
    assert certificate['start'] == 2 and certificate['endpoint'] == 1
    prime = certificate['rank_prime']
    assert sp.isprime(prime)
    assert modular_rank(maps[0], 300, prime) == 40
    rows1, rows2 = prepared or (integer_rows(maps[1], 700), integer_rows(maps[2], 560))
    selected = certificate['separating_rows_d1']
    assert len(selected) == len(set(selected)) == 260
    assert all(0 <= i < 700 for i in selected)
    # These rows determine every vector in im(d1), since rk(d1)=260 by
    # this lower bound and d1*d0=0. A nonzero kernel vector vanishing on
    # these rows is therefore independent of im(d1).
    _, pivots1 = echelon(dense_mod([rows1[i] for i in selected], 300, prime), prime)
    assert len(pivots1) == 260
    complement = [i for i in range(700) if i not in set(selected)]
    _, pivots2 = echelon(dense_mod(rows2, 700, prime, complement), prime)
    assert len(pivots2) == 439
    assert certificate['vector_coefficients'] == 'primitive integers'
    vector = {int(i): Fraction(int(value))
              for i, value in certificate['kernel_vector']}
    assert all(0 <= i < 700 for i in vector)
    assert reduce(gcd, (abs(value.numerator) for value in vector.values()), 0) == 1
    assert vector and not any(vector.get(i, 0) for i in selected)
    assert exact_kernel(rows2, vector)
    print('Q-CERTIFIED: rk(d0,d1,d2)=(40,260,439); '
          'Ext=(0,0,1,121); the rational kernel vector is outside im(d1).', flush=True)
    print('With the separately certified purity of every F(B) component, '
          'the exact first impure iterate is m*=2. No other F^2 endpoints are needed.',
          flush=True)


def search_certificate(dimensions, maps, max_primes):
    started = time.monotonic()
    assert dimensions == [40, 300, 700, 560]
    assert modular_rank(maps[0], 300, 1009) == 40
    rows1, rows2 = integer_rows(maps[1], 700), integer_rows(maps[2], 560)
    _, selected = echelon(dense_mod(rows1, 300, 1009).T.copy(), 1009)
    assert len(selected) == 260
    complement = [i for i in range(700) if i not in set(selected)]
    assert len(complement) == 440
    residues = [0] * 440
    modulus = 1
    normalization = None
    prime = 1009
    for count in range(1, max_primes + 1):
        if count == 2:
            prime = 1013
        elif count == 3:
            prime = int(sp.prevprime(2 ** 30))
        elif count > 3:
            prime = int(sp.prevprime(prime))
        matrix, pivots = echelon(dense_mod(rows2, 700, prime, complement), prime)
        if len(pivots) == 440:
            print(f'Q-PURE: prime {prime} gives rank(d2)=440. No kernel certificate.', flush=True)
            return None
        if len(pivots) != 439:
            print(f'SKIP prime {prime}: rank lower bound {len(pivots)}.', flush=True)
            continue
        vector, free = one_dimensional_kernel(matrix, pivots, prime)
        if normalization is None:
            normalization = free
        if not vector[normalization]:
            print(f'SKIP prime {prime}: normalization coordinate vanishes.', flush=True)
            continue
        scale = pow(vector[normalization], -1, prime)
        vector = [value * scale % prime for value in vector]
        inverse = pow(modulus % prime, -1, prime)
        residues = [old + modulus * ((new - old % prime) * inverse % prime)
                    for old, new in zip(residues, vector)]
        modulus *= prime
        reconstructed = []
        for value in residues:
            rational = rational_reconstruct(value, modulus)
            if rational is None:
                break
            reconstructed.append(rational)
        if len(reconstructed) == len(residues):
            candidate = {j: value for j, value in zip(complement, reconstructed) if value}
            if exact_kernel(rows2, candidate):
                certificate = {
                    'schema': 'nc-p3-binary-serre-kernel-v1', 'date': '2026-12-02',
                    'start': 2, 'endpoint': 1, 'dimensions': dimensions, 'rank_prime': 1009,
                    'separating_rows_d1': selected,
                    'vector_coefficients': 'primitive integers',
                    'kernel_vector': [[j, str(value)]
                                      for j, value in primitive_vector(candidate).items()],
                }
                verify_certificate(dimensions, maps, certificate, prepared=(rows1, rows2))
                print(f'EXACT WITNESS: {len(candidate)} nonzero coordinates; '
                      f'{count} modular attempts, modulus {modulus.bit_length()} bits; '
                      f'{time.monotonic() - started:.2f}s search.', flush=True)
                return certificate
        if count <= 3 or count % 5 == 0:
            print(f'SEARCH attempt={count}, modulus_bits={modulus.bit_length()}, '
                  f'reconstructed_prefix={len(reconstructed)}/440; '
                  f'{time.monotonic() - started:.2f}s.', flush=True)
    raise RuntimeError('No exact Q witness within the modular budget; no Q-obstruction inferred')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parents[1] / 'research/certificates/binary_serre_s2_e1_kernel.json'
    parser.add_argument('--certificate', type=Path, default=default)
    parser.add_argument('--search', action='store_true')
    parser.add_argument('--max-primes', type=int, default=1000)
    args = parser.parse_args()
    started = time.monotonic()
    dimensions, maps = build_component()
    print(f'Q input and head reduction verified; {time.monotonic() - started:.2f}s.', flush=True)
    if args.search:
        certificate = search_certificate(dimensions, maps, args.max_primes)
        if certificate is not None:
            args.certificate.parent.mkdir(parents=True, exist_ok=True)
            args.certificate.write_text(json.dumps(certificate, ensure_ascii=False,
                                                   separators=(',', ':')) + '\n')
            print(f'SAVED exact kernel certificate: {args.certificate}', flush=True)
    else:
        certificate = json.loads(args.certificate.read_text())
        verify_certificate(dimensions, maps, certificate)
    print(f'DONE: {time.monotonic() - started:.2f}s.', flush=True)


if __name__ == '__main__':
    main()
