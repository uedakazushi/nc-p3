#!/usr/bin/env python3
"""Evaluate external complex matrices exactly at Q(i)-valued parameters.

Matrix entries are [real numerator, imaginary numerator, real denominator].
values supplies one pair of rational strings per parameter. All specified
open units and denominators must be nonzero. Both coefficient characters are
evaluated at the SAME parameter point; the parameter values are not conjugated.
Optional selections exports exact determinants, including their zero status.
Point ranks do not certify a family, all-degree AS properties or components.
"""
import argparse
from fractions import Fraction
import json
from pathlib import Path

from flint import fmpq_mpoly, fmpq_mpoly_ctx


class Gaussian:
    def __init__(self, real=0, imaginary=0):
        self.a, self.b = Fraction(real), Fraction(imaginary)

    def __add__(self, other):
        return Gaussian(self.a+other.a, self.b+other.b)

    def __neg__(self):
        return Gaussian(-self.a, -self.b)

    def __sub__(self, other):
        return self+-other

    def __mul__(self, other):
        return Gaussian(self.a*other.a-self.b*other.b, self.a*other.b+self.b*other.a)

    def __truediv__(self, other):
        norm = other.a**2+other.b**2
        assert norm, 'Zero denominator at the parameter point'
        return Gaussian((self.a*other.a+self.b*other.b)/norm,
                        (self.b*other.a-self.a*other.b)/norm)

    def __bool__(self):
        return bool(self.a or self.b)

    def text(self):
        return [str(self.a), str(self.b)]


def elimination(raw):
    matrix = [row[:] for row in raw]
    assert matrix and matrix[0] and all(len(row) == len(matrix[0]) for row in matrix)
    rank, determinant = 0, Gaussian(1)
    for column in range(len(matrix[0])):
        pivot = next((k for k in range(rank, len(matrix)) if matrix[k][column]), None)
        if pivot is None:
            continue
        if pivot != rank:
            matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
            determinant = -determinant
        value = matrix[rank][column]
        determinant = determinant*value
        matrix[rank] = [entry/value for entry in matrix[rank]]
        for k in range(rank+1, len(matrix)):
            value = matrix[k][column]
            matrix[k] = [a-value*b for a, b in zip(matrix[k], matrix[rank])]
        rank += 1
        if rank == len(matrix):
            break
    if len(raw) != len(raw[0]) or rank != len(raw):
        determinant = Gaussian()
    return rank, determinant


def certificate(data):
    names = data['parameters']
    assert names and len(names) == len(set(names))
    assert len(data['values']) == len(names)
    assert all(len(pair) == 2 and all(isinstance(v, str) and '.' not in v for v in pair)
               for pair in data['values'])
    values = [Gaussian(*pair) for pair in data['values']]
    context = fmpq_mpoly_ctx.get(names, ordering='lex')
    powers = [[Gaussian(1)] for _ in names]
    monomials, polynomials = {}, {}

    def evaluate(text):
        assert isinstance(text, str) and '.' not in text
        if text in polynomials:
            return polynomials[text]
        polynomial = fmpq_mpoly(text.replace('**', '^'), context)
        result = Gaussian()
        for key, coefficient in polynomial.to_dict().items():
            key = tuple(map(int, key))
            if key not in monomials:
                value = Gaussian(1)
                for j, exponent in enumerate(key):
                    while len(powers[j]) <= exponent:
                        powers[j].append(powers[j][-1]*values[j])
                    value = value*powers[j][exponent]
                    if not value:
                        break
                monomials[key] = value
            if monomials[key]:
                result = result+Gaussian(str(coefficient))*monomials[key]
        polynomials[text] = result
        return result

    assert all(evaluate(unit) for unit in data['unit_polynomials']), 'Point outside supplied open set'
    plus, minus = [], []
    imaginary_unit = Gaussian(0, 1)
    for row in data['matrix']:
        plus_row, minus_row = [], []
        for triple in row:
            assert len(triple) == 3
            a, b, denominator = map(evaluate, triple)
            assert denominator
            plus_row.append((a+imaginary_unit*b)/denominator)
            minus_row.append((a-imaginary_unit*b)/denominator)
        plus.append(plus_row)
        minus.append(minus_row)
    ranks = [elimination(matrix)[0] for matrix in [plus, minus]]
    minors = []
    for selection in data.get('selections', []):
        rows, columns = selection['rows'], selection['columns']
        assert rows and len(rows) == len(columns)
        assert len(rows) == len(set(rows)) and len(columns) == len(set(columns))
        assert all(isinstance(i, int) and 0 <= i < len(plus) for i in rows)
        assert all(isinstance(j, int) and 0 <= j < len(plus[0]) for j in columns)
        determinants = [elimination([[matrix[i][j] for j in columns] for i in rows])[1]
                        for matrix in [plus, minus]]
        minors.append(dict(rows=rows, columns=columns,
                           determinants=[q.text() for q in determinants],
                           zero=[not bool(q) for q in determinants]))
    return dict(field='Q(i)', parameters=names, values=data['values'],
                allowed_open='PASS', character_ranks=ranks, realification_rank=sum(ranks),
                selected_minors=minors,
                limits='Exact ranks only at this point; parameter values were not conjugated.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    answer = certificate(json.loads(Path(args.input).read_text()))
    Path(args.output).write_text(json.dumps(answer, indent=2))
    print('CERTIFIED_POINT_CHARACTER_RANKS', answer['character_ranks'])
