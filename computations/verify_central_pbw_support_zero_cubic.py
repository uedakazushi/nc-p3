"""Lift support-zero directions on the 17-dimensional cone through degree eight."""

import sympy as sp
from sympy.polys.rings import ring

import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_obstructions import slice_data


def blocks(cut, vector):
    matrix = base.flatten(vector, cut["left"], cut["right"])
    rows, columns = cut["rows"], cut["cols"]
    return (cut["u"] * matrix[:, columns], matrix.extract(rows, columns),
            matrix[rows, :] * cut["v"])


def schur_coefficient(cuts, lifts, reduce):
    """Nonlinear coefficient of degree len(lifts) + 1 in both Schur complements."""
    order = len(lifts) + 1
    residuals = []
    for cut in cuts:
        coefficients = [blocks(cut, vector) for vector in lifts]
        solved = [sp.zeros(6, 10)]
        for degree, (_, _, right) in enumerate(coefficients, 1):
            right = right.copy()
            for earlier in range(1, degree):
                right -= coefficients[earlier - 1][1] * solved[degree - earlier]
            solved.append((cut["inverse"] * right).applyfunc(reduce))
        residual = -sum(
            (left * solved[order - degree]
             for degree, (left, _, _) in enumerate(coefficients, 1)),
            sp.zeros(10),
        )
        residuals.append(sp.Matrix(list(residual)).applyfunc(reduce))
    return sp.Matrix.vstack(*residuals)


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

    polynomial_ring, *_ = ring(variables, sp.QQ)
    modulus = polynomial_ring.from_expr(q)

    def reduce(expression):
        return polynomial_ring.from_expr(expression).rem(modulus).as_expr()

    def normal_lift(residual):
        correction = sp.zeros(256, 1)
        for column, coefficient in zip(columns, -solve * residual[rows, :]):
            correction[column] = coefficient
        assert (linear * correction + residual).applyfunc(reduce).is_zero_matrix
        return correction

    direction = sp.Matrix.hstack(*basis) * sp.Matrix(coordinates)
    lifts = [direction]
    lifts.append(normal_lift(schur_coefficient(cuts, lifts, reduce)))

    first_blocks = [blocks(cut, direction) for cut in cuts]

    def derivative(vector):
        coefficients = []
        for cut, (left, _, right) in zip(cuts, first_blocks):
            delta_left, _, delta_right = blocks(cut, vector)
            inverse = cut["inverse"]
            coefficient = -left * inverse * delta_right - delta_left * inverse * right
            coefficients.append(sp.Matrix(list(coefficient)))
        return cokernel * sp.Matrix.vstack(*coefficients)

    def projected_coefficient():
        return (cokernel * schur_coefficient(cuts, lifts, reduce)).applyfunc(reduce)

    numerator = (-x[1]*x[17]*x[6] + x[1]*x[20]*x[5] + x[10]*x[18]*x[8]
                 + x[10]*x[3]*x[5] + x[11]*x[19]*x[7] + x[11]*x[20]*x[9]
                 - x[12]*x[15]*x[8] - x[12]*x[3]*x[4] + x[14]*x[18]*x[7]
                 - x[14]*x[2]*x[6] - x[15]*x[17]*x[9] - x[19]*x[2]*x[4])
    axis = sp.eye(23)[:, 14]
    assert (projected_coefficient() + 4*numerator*axis).applyfunc(reduce).is_zero_matrix
    paired_indices = (4, 5, 6, 11, 15, 18)
    partials = [sp.diff(q, x[index]) for index in paired_indices]
    for index, partial in zip(paired_indices, partials):
        assert derivative(basis[index]) == -4*partial*axis

    def cancel_axis(residual):
        assert residual == residual[14]*axis
        quotients, remainder = sp.reduced(residual[14], partials, *variables)
        assert remainder == 0
        lifts[-1] += sum(
            (coefficient*basis[index]/4
             for coefficient, index in zip(quotients, paired_indices)),
            sp.zeros(256, 1),
        )

    cancel_axis(-4*numerator*axis)
    lifts.append(normal_lift(schur_coefficient(cuts, lifts, reduce)))

    quartic = projected_coefficient()
    assert quartic == (4*x[11]**2*x[6]**2 - 4*x[11]*x[15]*x[5]*x[6])*axis
    cancel_axis(quartic)
    lifts.append(normal_lift(schur_coefficient(cuts, lifts, reduce)))

    # Cancel the off-axis quintic entries using the v, u, w directions.
    a = x[10]*x[12]*x[6]**2 - x[14]*x[19]*x[5]**2
    b = x[11]**2*x[3]*x[8]
    transverse = -b*basis[0]/6 + (-a + b/3)*basis[13] + 2*b*basis[16]/3
    quintic = projected_coefficient()
    lifts[-1] -= transverse
    cancel_axis((quintic - derivative(transverse)).applyfunc(reduce))
    lifts.append(normal_lift(schur_coefficient(cuts, lifts, reduce)))
    # Three rows recover the polynomial v, u, w correction. Check exact
    # divisibility before solving; no coordinate is inverted in the lift.
    normal_indices = (0, 13, 16)
    selected_rows = (1, 12, 13)
    factors = (x[10], x[1], x[2])
    coefficient_matrix = sp.Matrix([[8, 0, -1], [0, 1, -2], [0, 1, 1]])
    normal_jacobian = sp.Matrix.hstack(*(derivative(basis[i]) for i in normal_indices))
    assert normal_jacobian[list(selected_rows), :] == sp.diag(*factors)*coefficient_matrix
    for order in (6, 7, 8):
        residual = projected_coefficient()
        row_quotients = []
        for row, factor in zip(selected_rows, factors):
            quotient, remainder = sp.div(residual[row], factor, *variables)
            assert remainder == 0, (order, row)
            row_quotients.append(quotient)
        coefficients = coefficient_matrix.inv() * sp.Matrix(row_quotients)
        transverse = sum(
            (coefficient*basis[index]
             for coefficient, index in zip(coefficients, normal_indices)),
            sp.zeros(256, 1),
        )
        lifts[-1] -= transverse
        cancel_axis((residual - derivative(transverse)).applyfunc(reduce))
        lifts.append(normal_lift(schur_coefficient(cuts, lifts, reduce)))
        print(f"Universal lift through degree {order} verified on the 17-dimensional component.")


if __name__ == "__main__":
    compute()
