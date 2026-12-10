#!/usr/bin/env python3
"""Exact selected minors over Q(i), with rational polynomial denominators.

Input uses the same [real numerator, imaginary numerator, real denominator]
entries as verify_external_complex_rank.py, plus selections=[{rows,columns}].
All denominators must be products of the supplied allowed units. Polynomial
Bareiss division is checked for zero remainder; its temporary pivots need not
be units. Row/column contents are retained in a separate exact scale, never
discarded. Norm factorization is checked by multiplication before allowed
unit factors are removed. No finite sample, AS or full-rank claim is inferred.
Set factor_norms=false when the complex determinants themselves are needed:
their exact contents remain present, but norm factors are returned as null
with NOT_REQUESTED status, never as an empty list asserting a unit norm.
"""
import argparse
import json
from pathlib import Path

from flint import fmpq_mpoly, fmpq_mpoly_ctx


def determinant_parts(matrix, context):
    """Return (real, imaginary, scale) for the polynomial determinant."""
    n = len(matrix)
    assert n and all(len(row) == n for row in matrix)
    one, zero = context.constant(1), context.constant(0)
    work = [[tuple(value) for value in row] for row in matrix]
    scale, sign = one, 1

    def multiply(a, b):
        return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]

    def subtract(a, b):
        return a[0]-b[0], a[1]-b[1]

    def exact_divide(a, b):
        norm = b[0]*b[0]+b[1]*b[1]
        assert norm
        x, r = divmod(a[0]*b[0]+a[1]*b[1], norm)
        y, s = divmod(a[1]*b[0]-a[0]*b[1], norm)
        assert not r and not s, 'Nonexact Bareiss division'
        return x, y

    for i in range(n):
        values = [p for value in work[i] for p in value if p]
        if not values:
            return zero, zero, one
        common = values[0]
        for value in values[1:]:
            common = common.gcd(value)
        for j in range(n):
            a, r = divmod(work[i][j][0], common)
            b, s = divmod(work[i][j][1], common)
            assert not r and not s
            work[i][j] = a, b
        scale *= common
    for j in range(n):
        values = [p for row in work for p in row[j] if p]
        if not values:
            return zero, zero, one
        common = values[0]
        for value in values[1:]:
            common = common.gcd(value)
        for i in range(n):
            a, r = divmod(work[i][j][0], common)
            b, s = divmod(work[i][j][1], common)
            assert not r and not s
            work[i][j] = a, b
        scale *= common
    previous = one, zero
    for k in range(n-1):
        choices = [(len(work[i][j][0].to_dict())+len(work[i][j][1].to_dict()), i, j)
                   for i in range(k, n) for j in range(k, n) if any(work[i][j])]
        if not choices:
            return zero, zero, one
        _, i, j = min(choices)
        if i != k:
            work[i], work[k] = work[k], work[i]
            sign = -sign
        if j != k:
            for row in work:
                row[k], row[j] = row[j], row[k]
            sign = -sign
        pivot = work[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                work[i][j] = exact_divide(subtract(multiply(pivot, work[i][j]),
                                                    multiply(work[i][k], work[k][j])), previous)
            work[i][k] = zero, zero
        previous = pivot
    return sign*work[-1][-1][0], sign*work[-1][-1][1], scale


def certificate(data):
    names = data['parameters']
    assert names and len(names) == len(set(names))
    context = fmpq_mpoly_ctx.get(names, ordering='lex')
    one = context.constant(1)
    factor_norms = data.get('factor_norms', True)
    assert isinstance(factor_norms, bool)

    def polynomial(text):
        assert isinstance(text, str) and '.' not in text
        return fmpq_mpoly(text.replace('**', '^'), context)

    def factor(value):
        assert value
        coefficient, decomposition = value.factor()
        reconstructed = context.constant(coefficient)
        for f, exponent in decomposition:
            reconstructed *= f**exponent
        assert reconstructed == value
        return decomposition

    allowed = []
    for text in data['unit_polynomials']:
        for f, _ in factor(polynomial(text)):
            f /= f.leading_coefficient()
            if f not in allowed:
                allowed.append(f)

    def unit(value):
        if not value:
            return False
        for f in allowed:
            while not value.is_constant():
                q, remainder = divmod(value, f)
                if remainder:
                    break
                value = q
        return value.is_constant()

    raw = data['matrix']
    assert raw and raw[0] and all(len(row) == len(raw[0]) for row in raw)
    records = []
    for selection in data['selections']:
        rows, columns = selection['rows'], selection['columns']
        assert rows and len(rows) == len(columns)
        assert len(set(rows)) == len(rows) and len(set(columns)) == len(columns)
        assert all(isinstance(i, int) and 0 <= i < len(raw) for i in rows)
        assert all(isinstance(j, int) and 0 <= j < len(raw[0]) for j in columns)
        matrix, denominators = [], []
        for i in rows:
            row = []
            for j in columns:
                assert len(raw[i][j]) == 3
                a, b, d = (polynomial(text) for text in raw[i][j])
                assert unit(d), 'Denominator is not an allowed unit'
                row.append((a, b, d))
            denominator = one
            for _, _, d in row:
                denominator = denominator*d/denominator.gcd(d)
            assert unit(denominator)
            denominators.append(str(denominator))
            cleared = []
            for a, b, d in row:
                quotient, remainder = divmod(denominator, d)
                assert not remainder
                cleared.append((a*quotient, b*quotient))
            matrix.append(cleared)
        a, b, scale = determinant_parts(matrix, context)
        norm = a*a+b*b if factor_norms else None
        factors = [] if factor_norms else None
        if norm and factor_norms:
            for value, power in [(scale, 2), (norm, 1)]:
                for f, exponent in factor(value):
                    if unit(f):
                        continue
                    f /= f.leading_coefficient()
                    previous = next((record for record in factors if record['polynomial'] == str(f)), None)
                    if previous:
                        previous['exponent'] += power*int(exponent)
                    else:
                        factors.append({'polynomial': str(f), 'exponent': power*int(exponent)})
        record = dict(rows=rows, columns=columns, clearing_denominators=denominators,
                      determinant_parts=[str(a), str(b), str(scale)],
                      zero=not bool(a or b), nonunit_norm_factors=factors,
                      polynomial_divisions='EXACT',
                      factor_product_identities='PASS' if factor_norms else 'NOT_REQUESTED')
        records.append(record)
    return dict(field='Q(i)', parameters=names, unit_polynomials=data['unit_polynomials'],
                selected_minors=records,
                norm_factorization_requested=factor_norms,
                limits='Only selected minors and requested norm factorizations; no rank-cover or AS assertion.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    answer = certificate(json.loads(Path(args.input).read_text()))
    Path(args.output).write_text(json.dumps(answer))
    print('CERTIFIED_SELECTED_MINORS', len(answer['selected_minors']))
