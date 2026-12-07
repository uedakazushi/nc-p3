"""Lift support-zero directions on the 17-dimensional cone through degree three."""

import sympy as sp

import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_obstructions import slice_data


def blocks(cut, vector):
    matrix = base.flatten(vector, cut["left"], cut["right"])
    rows, columns = cut["rows"], cut["cols"]
    return (cut["u"] * matrix[:, columns], matrix.extract(rows, columns),
            matrix[rows, :] * cut["v"])


def compute():
    cuts, linear, basis, _ = slice_data()
    columns = list(linear.rref()[1])
    pivot_columns = linear[:, columns]
    rows = list(pivot_columns.T.rref()[1])
    solve = pivot_columns[rows, :].inv()
    cokernel = sp.Matrix.hstack(*linear.T.nullspace()).T

    coordinates = list(sp.symbols("x0:21"))
    for index in (0, 13, 16):
        coordinates[index] = sp.S.Zero
    x = coordinates
    q = x[4]*x[18] - x[5]*x[15] + x[6]*x[11]
    variables = [symbol for symbol in coordinates if symbol != 0]

    def reduce(expression):
        return sp.reduced(sp.expand(expression), [q], *variables)[1]

    direction = sp.Matrix.hstack(*basis) * sp.Matrix(coordinates)
    first_blocks = [blocks(cut, direction) for cut in cuts]
    second = sp.Matrix.vstack(*(sp.Matrix(list(-a * cut["inverse"] * c))
                               for cut, (a, _, c) in zip(cuts, first_blocks)))
    assert (cokernel * second).applyfunc(reduce) == sp.zeros(23, 1)
    correction = sp.zeros(256, 1)
    for column, coefficient in zip(columns, -solve * second[rows, :]):
        correction[column] = coefficient

    def cubic(vector, inverse_term):
        coefficients = []
        for cut, (a, b, c) in zip(cuts, first_blocks):
            d, _, f = blocks(cut, vector)
            inverse = cut["inverse"]
            coefficient = -a * inverse * f - d * inverse * c
            if inverse_term:
                coefficient += a * inverse * b * inverse * c
            coefficients.append(sp.Matrix(list(coefficient)))
        return cokernel * sp.Matrix.vstack(*coefficients)

    numerator = (-x[1]*x[17]*x[6] + x[1]*x[20]*x[5] + x[10]*x[18]*x[8]
                 + x[10]*x[3]*x[5] + x[11]*x[19]*x[7] + x[11]*x[20]*x[9]
                 - x[12]*x[15]*x[8] - x[12]*x[3]*x[4] + x[14]*x[18]*x[7]
                 - x[14]*x[2]*x[6] - x[15]*x[17]*x[9] - x[19]*x[2]*x[4])
    axis = sp.eye(23)[:, 14]
    assert (cubic(correction, True) + 4*numerator*axis).applyfunc(reduce).is_zero_matrix
    paired_indices = (4, 5, 6, 11, 15, 18)
    for index in paired_indices:
        assert cubic(basis[index], False) == -4*sp.diff(q, x[index])*axis
    # Divide the cubic by the linear partials of q to construct a polynomial
    # tangent correction to the second coefficient, even at singular points.
    partials = [sp.diff(q, x[index]) for index in paired_indices]
    quotients, remainder = sp.reduced(numerator, partials, *variables)
    assert remainder == 0
    second_lift = correction - sum(
        (coefficient*basis[index] for coefficient, index in zip(quotients, paired_indices)),
        sp.zeros(256, 1),
    )
    assert (cubic(second_lift, True)).applyfunc(reduce).is_zero_matrix
    print("Cubic lift verified on the entire 17-dimensional quadratic component.")



if __name__ == "__main__":
    compute()
