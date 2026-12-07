"""Exact support-zero initial ideal and Hilbert function through degree six.

The two rank-six Schur complements are restricted to a complement to the
58-dimensional orbit. Their 177 independent linear equations are eliminated
recursively. All products of the remaining 23 equations by monomials of the
required degrees are then row-reduced over Q, with smaller total degree first.
Thus this checks the *complete* initial ideal through degree six, not selected
arc obstructions. It does not assert that there are no later generators.

Run from the repository root:
    python computations/verify_central_pbw_support_zero_low_degree_initial.py
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb

import sympy as sp
from sympy.polys.rings import ring

from verify_central_pbw_rank_six_tangent import flatten
from verify_central_pbw_support_zero_obstructions import slice_data


def sparse_rows(matrix):
    return [[(j, sp.QQ.convert(value)) for j, value in enumerate(row) if value]
            for row in matrix.tolist()]


def constant_product(matrix, vector, zero):
    return [sum((coefficient * vector[j] for j, coefficient in row), zero)
            for row in matrix]


def matrix_product(left, right, zero):
    columns = list(zip(*right))
    return [[sum((a*b for a, b in zip(row, column) if a and b), zero)
             for column in columns] for row in left]


def subtract(left, right):
    return [[a-b for a, b in zip(row, other)]
            for row, other in zip(left, right)]


def schur_jets(maximum):
    cuts, linear, basis, _ = slice_data()
    columns = list(linear.rref()[1])
    rows = list(linear[:, columns].T.rref()[1])
    assert len(columns) == len(rows) == 177
    solve = sparse_rows(linear.extract(rows, columns).inv())
    cokernel = sp.Matrix.hstack(*linear.T.nullspace()).T
    assert cokernel.shape == (23, 200)
    projection = sparse_rows(cokernel)
    polynomial_ring, *variables = ring(
        ','.join(f'x{i}' for i in range(21)), sp.QQ)
    zero = polynomial_ring.zero

    # Every block is a fixed rational linear map of the 256 tensor entries.
    block_maps, inverses = [], []
    for cut in cuts:
        maps = [[], [], []]
        for j in range(256):
            vector = sp.zeros(256, 1)
            vector[j] = 1
            matrix = flatten(vector, cut['left'], cut['right'])
            entries = (
                cut['u'] * matrix[:, cut['cols']],
                matrix.extract(cut['rows'], cut['cols']),
                matrix[cut['rows'], :] * cut['v'],
            )
            for target, entry in zip(maps, entries):
                target.append(sp.Matrix(list(entry)))
        block_maps.append([sparse_rows(sp.Matrix.hstack(*entry))
                           for entry in maps])
        inverses.append([
            [polynomial_ring.ground_new(sp.QQ.convert(value)) for value in row]
            for row in cut['inverse'].tolist()
        ])

    def blocks(vector):
        answer = []
        for maps in block_maps:
            parts = []
            for matrix, width in zip(maps, (6, 6, 10)):
                entries = constant_product(matrix, vector, zero)
                parts.append([entries[i:i+width]
                              for i in range(0, len(entries), width)])
            answer.append(parts)
        return answer

    tangent = constant_product(sparse_rows(sp.Matrix.hstack(*basis)),
                               variables, zero)
    coefficients = [blocks(tangent)]
    jets = {}
    for degree in range(2, maximum+1):
        residual = []
        for cut_index, inverse in enumerate(inverses):
            solved = [None]
            for d, parts in enumerate(coefficients, 1):
                right = parts[cut_index][2]
                for earlier in range(1, d):
                    right = subtract(right, matrix_product(
                        coefficients[earlier-1][cut_index][1],
                        solved[d-earlier], zero))
                solved.append(matrix_product(inverse, right, zero))
            nonlinear = [[zero]*10 for _ in range(10)]
            for d, parts in enumerate(coefficients, 1):
                nonlinear = subtract(nonlinear, matrix_product(
                    parts[cut_index][0], solved[degree-d], zero))
            residual.extend(value for row in nonlinear for value in row)
        projected = constant_product(projection, residual, zero)
        jets[degree] = [
            {monomial: Fraction(str(coefficient))
             for monomial, coefficient in polynomial.items()}
            for polynomial in projected
        ]
        correction = [zero]*256
        for column, value in zip(columns, constant_product(
                solve, [residual[row] for row in rows], zero)):
            correction[column] = -value
        coefficients.append(blocks(correction))
    return jets


def monomials(degree):
    for indices in combinations_with_replacement(range(21), degree):
        exponent = [0]*21
        for i in indices:
            exponent[i] += 1
        yield tuple(exponent)


def shifted(polynomial, monomial):
    answer = {}
    for exponent, coefficient in polynomial.items():
        new = tuple(a+b for a, b in zip(exponent, monomial))
        answer[(sum(new), new)] = coefficient
    return answer


class RationalEchelon:
    """Sparse row space, ordered by increasing total degree, then exponent."""

    def __init__(self):
        self.rows = {}
        self.dimensions = Counter()

    def reduce(self, vector):
        vector = dict(vector)
        while vector:
            pivot = min(vector)
            if pivot not in self.rows:
                return vector
            coefficient = vector[pivot]
            for key, value in self.rows[pivot].items():
                updated = vector.get(key, 0) - coefficient*value
                if updated:
                    vector[key] = updated
                else:
                    vector.pop(key, None)
        return vector

    def normal_form(self, vector):
        vector = dict(vector)
        remainder = {}
        while vector:
            pivot = min(vector)
            if pivot not in self.rows:
                remainder[pivot] = vector.pop(pivot)
                continue
            coefficient = vector[pivot]
            for key, value in self.rows[pivot].items():
                updated = vector.get(key, 0) - coefficient*value
                if updated:
                    vector[key] = updated
                else:
                    vector.pop(key, None)
        return remainder

    def insert(self, vector):
        vector = self.reduce(vector)
        if not vector:
            return False
        pivot = min(vector)
        coefficient = vector[pivot]
        self.rows[pivot] = {key: value/coefficient
                            for key, value in vector.items()}
        self.dimensions[pivot[0]] += 1
        return True


def quartics():
    terms = [
        [(-1, 0, 1, 1, 18), (1, 0, 14, 14, 5), (-1, 0, 10, 10, 6)],
        [(-1, 0, 17, 17, 4), (1, 0, 2, 2, 15), (1, 0, 12, 12, 6)],
        [(1, 0, 20, 20, 4), (-1, 0, 19, 19, 5), (-1, 0, 3, 3, 11)],
        [(1, 0, 9, 9, 18), (-1, 0, 7, 7, 15), (1, 0, 8, 8, 11)],
    ]
    answer = []
    for row in terms:
        polynomial = {}
        for coefficient, *indices in row:
            exponent = [0]*21
            for i in indices:
                exponent[i] += 1
            polynomial[tuple(exponent)] = Fraction(coefficient)
        answer.append(polynomial)
    return answer


def compute():
    maximum = 6
    jets = schur_jets(maximum)
    monomial_lists = {d: list(monomials(d)) for d in range(maximum-1)}
    expected = RationalEchelon()
    for degree in range(maximum-2, -1, -1):
        for monomial in monomial_lists[degree]:
            for equation in jets[2]:
                if equation:
                    expected.insert(shifted(equation, monomial))
    assert dict(expected.dimensions) == {
        2: 19, 3: 381, 4: 3735, 5: 24534, 6: 126045}
    for degree in range(maximum-4, -1, -1):
        for monomial in monomial_lists[degree]:
            for equation in quartics():
                expected.insert(shifted(equation, monomial))
    dimensions = {2: 19, 3: 381, 4: 3739, 5: 24606, 6: 126291}
    assert dict(expected.dimensions) == dimensions

    actual = RationalEchelon()
    for degree in range(maximum-2, -1, -1):
        equations = [
            {exponent: value for d in range(2, maximum-degree+1)
             for exponent, value in jets[d][j].items()}
            for j in range(23)
        ]
        for monomial in monomial_lists[degree]:
            for equation in equations:
                if equation:
                    actual.insert(shifted(equation, monomial))
    assert dict(actual.dimensions) == dimensions
    # Check the actual homogeneous leading subspaces, not just their ranks.
    for pivot, row in actual.rows.items():
        initial = {key: value for key, value in row.items()
                   if key[0] == pivot[0]}
        assert not expected.reduce(initial)

    # Six products of the twelve cubic nilpotent classes remain independent.
    squares = RationalEchelon()
    for mixed, first, second in [(4, 17, 20), (18, 1, 9), (5, 14, 19),
                                 (15, 2, 7), (6, 10, 12), (11, 3, 8)]:
        exponent = [0]*21
        for i in (0, 0, mixed, mixed, first, second):
            exponent[i] += 1
        remainder = expected.normal_form({(6, tuple(exponent)): Fraction(1)})
        assert squares.insert(remainder)
    assert squares.dimensions == {6: 6}
    hilbert = [comb(20+d, d)-dimensions.get(d, 0)
               for d in range(maximum+1)]
    assert hilbert == [1, 21, 212, 1390, 6887, 28524, 103939]
    print('Complete initial ideal through degree six: J2 plus four quartics.')
    print('Ideal dimensions in degrees 2..6:', [dimensions[d] for d in range(2, 7)])
    print('Tangent Hilbert function in degrees 0..6:', hilbert)
    print('The six degree-six nilradical products are linearly independent over Q.')


if __name__ == '__main__':
    compute()
