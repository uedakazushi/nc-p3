"""Independent native-flint reconstruction for prescribed original pivots.

2026-12-03 / v1. Same return interface as prescribed_kernel, with no
change to its implementation or its callers. The fractional arithmetic
is shared with cubic_cone_genus_two_flint_kernel. Every original row,
the pivot-product minor, and distinguished free coordinates are checked.
Callers must separately prove that the minor and free coordinates are
units before using a frame at every parameter value.
"""
from __future__ import annotations

import flint
import sympy as sp
from cubic_cone_genus_two_flint_kernel import (
    fraction_class, sympy_to_flint, flint_to_sympy)


def prescribed_kernel_flint(matrix, parameters, pivot_pairs):
    matrix = sp.Matrix(matrix)
    parameters = tuple(parameters)
    context = flint.fmpq_mpoly_ctx.get(tuple(map(str, parameters)), 'lex')
    Fraction = fraction_class(context)
    zero, one = context.constant(0), context.constant(1)
    original = {
        i: {j: sympy_to_flint(x, parameters, context)
            for j, x in enumerate(row) if x}
        for i, row in enumerate(matrix.tolist())}
    original = {i: row for i, row in original.items() if row}
    rows = {i: {j: Fraction(x) for j, x in row.items()}
            for i, row in original.items()}
    determinant = Fraction(one)
    pivots = []
    for i, j in pivot_pairs:
        assert i in rows and j in rows[i], (i, j)
        value = rows[i][j]
        determinant = determinant * value
        pivot = {k: x / value for k, x in rows.pop(i).items() if k != j}
        for index in list(rows):
            row = rows[index]
            if j not in row:
                continue
            scale = row.pop(j)
            for k, x in pivot.items():
                new = row.get(k, Fraction(zero)) - scale * x
                if new:
                    row[k] = new
                else:
                    row.pop(k, None)
            if not row:
                rows.pop(index)
        pivots.append((j, pivot))
    assert not rows, 'Prescribed pivots do not exhaust the original operator'
    columns = [j for j, _ in pivots]
    assert len(columns) == len(set(columns))
    free = [j for j in range(matrix.cols) if j not in columns]
    answer, free_values = [], []
    for index in free:
        vector = {index: Fraction(one)}
        for j, pivot in reversed(pivots):
            value = Fraction(zero)
            for k, x in pivot.items():
                value = value - x * vector.get(k, Fraction(zero))
            if value:
                vector[j] = value
        denominator = one
        for value in vector.values():
            denominator *= value.denominator / denominator.gcd(value.denominator)
        row = [vector[j].numerator * (denominator / vector[j].denominator)
               if j in vector else zero for j in range(matrix.cols)]
        content = zero
        for value in row:
            content = content.gcd(value)
        assert content
        row = [value / content for value in row]
        assert row[index] and all(not row[j] for j in free if j != index)
        for original_row in original.values():
            total = zero
            for j, coefficient in original_row.items():
                total += coefficient * row[j]
            assert not total, 'Original polynomial kernel identity failed'
        answer.append([flint_to_sympy(x, parameters) for x in row])
        free_values.append(flint_to_sympy(row[index], parameters))
    assert len(answer) + len(pivots) == matrix.cols
    assert determinant.denominator.is_constant()
    minor = sp.cancel(flint_to_sympy(determinant.numerator, parameters)
                      / flint_to_sympy(determinant.denominator, parameters))
    return sp.Matrix(answer), dict(
        rank=len(pivots), determinant=minor, free_columns=free,
        free_coordinates=free_values, rows=[i for i, _ in pivot_pairs],
        columns=columns, original_operator_kernel_verified=True,
        independent_native_prescribed_elimination=True)
