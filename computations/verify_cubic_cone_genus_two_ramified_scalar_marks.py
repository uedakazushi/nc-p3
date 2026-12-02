#!/usr/bin/env python3
"""A quartic coefficient obstruction to twenty cubic-independent marks.

2026-12-03 / v1.  Reconstruct the two specified-centre presentations from
the exact ramified-scalar certificate.  A nonzero 20-minor modulo a good
prime proves that their quartic 2-by-2 minors span dimension at least 20
in characteristic zero.  No saturation, flatness, or point count is used.
This does not exclude every centre of either five-section system.
"""
from __future__ import annotations
import argparse
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

PAIRS = list(combinations_with_replacement(range(4), 2))
QUARTICS = list(combinations_with_replacement(range(4), 4))
ROW_PAIRS = list(combinations(range(4), 2))
DEFAULT_INPUT = Path(__file__).with_name('cubic_cone_genus_two_ramified_scalar_certificate.json')


def reduction(encoded, prime, root):
    value = 0
    for i, coefficient in enumerate(encoded):
        q = Fraction(coefficient)
        assert q.denominator % prime
        value += q.numerator * pow(q.denominator, -1, prime) * pow(root, i, prime)
    return value % prime


def echelon_certificate(matrix, prime):
    """Return original row/column indices and determinant of a maximal minor."""
    work = [row[:] for row in matrix]
    permutation = list(range(len(work)))
    rows, columns = [], []
    rank = 0
    for col in range(len(work[0])):
        pivot = next((i for i in range(rank, len(work)) if work[i][col] % prime), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        permutation[rank], permutation[pivot] = permutation[pivot], permutation[rank]
        rows.append(permutation[rank]); columns.append(col)
        inverse = pow(work[rank][col], -1, prime)
        work[rank] = [v * inverse % prime for v in work[rank]]
        for i in range(rank + 1, len(work)):
            multiplier = work[i][col]
            if multiplier:
                work[i] = [(u - multiplier * v) % prime for u, v in zip(work[i], work[rank])]
        rank += 1
        if rank == len(work):
            break
    square = [[matrix[i][j] % prime for j in columns] for i in rows]
    determinant = 1
    for j in range(rank):
        pivot = next(i for i in range(j, rank) if square[i][j])
        if pivot != j:
            square[j], square[pivot] = square[pivot], square[j]
            determinant = -determinant
        pivot_value = square[j][j]
        determinant = determinant * pivot_value % prime
        inverse = pow(pivot_value, -1, prime)
        for i in range(j + 1, rank):
            multiplier = square[i][j] * inverse % prime
            square[i] = [(u - multiplier * v) % prime for u, v in zip(square[i], square[j])]
    assert determinant % prime
    return {'rank': rank, 'rows': rows, 'columns': columns,
            'determinant_residue': determinant % prime}


def quartic_coefficients(quadratic_matrix, prime):
    """21 symmetry-distinct minors, in the lexicographic 35 quartic monomials."""
    index = {monomial: i for i, monomial in enumerate(QUARTICS)}
    product_indices = [[index[tuple(sorted(u + v))] for v in PAIRS] for u in PAIRS]
    rows, labels = [], []
    for position, (i, j) in enumerate(ROW_PAIRS):
        for u, v in ROW_PAIRS[position:]:
            coefficients = [0] * len(QUARTICS)
            for m in range(10):
                for n in range(10):
                    coefficients[product_indices[m][n]] += (
                        quadratic_matrix[i][u][m] * quadratic_matrix[j][v][n]
                        - quadratic_matrix[i][v][m] * quadratic_matrix[j][u][n])
            rows.append([q % prime for q in coefficients]); labels.append([i, j, u, v])
    return rows, labels


def verify(data):
    kind = data['kind']
    assert kind in ('node', 'cusp')
    assert data['centre'] == [1, 2, 3, 5, 7]
    assert data['ten_component_rank'] == 10
    assert data['coefficient_basis'] == (['1', 'sqrt(2)'] if kind == 'node' else ['1'])
    prime, root = (17, 6) if kind == 'node' else (41, 0)
    if kind == 'node':
        assert root * root % prime == 2
    relations = [[0] * 40 for _ in range(4)]
    for i, row in enumerate(data['relation_rows_sparse']):
        assert len({j for j, _ in row}) == len(row)
        for j, value in row:
            assert 0 <= j < 40
            relations[i][j] = reduction(value, prime, root)
    T = [[reduction(value, prime, root) for value in row] for row in data['symmetrizer']]
    assert echelon_certificate(T, prime)['rank'] == 4
    S = [[[sum(T[i][v] * relations[j][10 * v + n] for v in range(4)) % prime
           for n in range(10)] for j in range(4)] for i in range(4)]
    assert all(S[i][j] == S[j][i] for i in range(4) for j in range(4))
    assert echelon_certificate([S[i][j] for i, j in PAIRS], prime)['rank'] == 10
    matrix, labels = quartic_coefficients(S, prime)
    certificate = echelon_certificate(matrix, prime)
    assert certificate['rank'] == 20
    # The usual three-term relation among the disjoint-index minors also
    # verifies the expected universal upper bound of twenty.
    label_index = {tuple(label): i for i, label in enumerate(labels)}
    a, b, d = (label_index[label] for label in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)))
    assert all((matrix[a][i] - matrix[b][i] + matrix[d][i]) % prime == 0 for i in range(35))
    result = {'kind': kind, 'centre': data['centre'], 'prime': prime,
              'sqrt2_image': root if kind == 'node' else None,
              'all_coefficient_denominators_are_units': True,
              'quartic_matrix_shape': [21, 35], 'minor_labels': labels,
              'nonzero_minor': certificate,
              'characteristic_zero_quartic_quotient_dimension_upper_bound': 15,
              'twenty_cubic_independent_marks': 'excluded at the specified centre'}
    print(kind, 'quartic rank20;', 'minor residue', certificate['determinant_residue'],
          'mod', prime, '; twenty marks excluded', flush=True)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, default=DEFAULT_INPUT)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    source = json.loads(args.input.read_text())
    assert sorted(r['kind'] for r in source['results']) == ['cusp', 'node']
    results = [verify(data) for data in source['results']]
    output = {'version': 1, 'date': '2026-12-03', 'input_certificate': args.input.name,
              'scope': 'Only centre (1,2,3,5,7), ramified scalar node/cusp; no all-centre conclusion',
              'quartic_monomials': [list(m) for m in QUARTICS], 'results': results}
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(output, indent=2) + '\n')
    print('PASS', flush=True)


if __name__ == '__main__':
    main()
