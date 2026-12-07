"""Check the generic quartic obstruction on the six dimension-six candidates."""

from itertools import combinations_with_replacement

import sympy as sp

from verify_central_pbw_support_zero_cubic import blocks, schur_coefficient
from verify_central_pbw_support_zero_obstructions import quadratic_columns, slice_data


def quartic_representatives(x):
    return {
        0: -6*x[0]*(x[1]**2*x[18] - x[14]**2*x[5] + x[10]**2*x[6]),
        4: 6*x[0]*(-x[17]**2*x[4] + x[2]**2*x[15] + x[12]**2*x[6]),
        11: 6*x[0]*(x[20]**2*x[4] - x[19]**2*x[5] - x[3]**2*x[11]),
        22: 6*x[0]*(x[9]**2*x[18] - x[7]**2*x[15] + x[8]**2*x[11]),
    }


def compute():
    cuts, linear, basis, _ = slice_data()
    frame = sp.Matrix.hstack(*basis)
    columns = list(linear.rref()[1])
    rows = list(linear[:, columns].T.rref()[1])
    solve = linear.extract(rows, columns).inv()
    cokernel = sp.Matrix.hstack(*linear.T.nullspace()).T
    x = sp.symbols("x0:21")

    def normal_lift(residual):
        result = sp.zeros(256, 1)
        for column, entry in zip(columns, -solve * residual[rows, :]):
            result[column] = sp.expand(entry)
        assert (linear * result + residual).applyfunc(sp.expand).is_zero_matrix
        return result

    groups = [(1, 4, 9), (2, 5, 7), (3, 6, 8),
              (14, 15, 19), (10, 11, 12), (17, 18, 20)]
    normals = sp.Matrix([[0, 1, -2], [0, 1, 1], [0, 2, -1],
                         [8, -1, 1], [8, 0, -1], [8, 1, 0]])
    cases = [
        (0, 5, 4, {0: 3*x[0]*x[1]**2*x[18]/2, 22: -3*x[0]*x[18]*x[9]**2/2}),
        (0, 5, 18, {4: 3*x[0]*x[17]**2*x[4]/2, 11: -3*x[0]*x[20]**2*x[4]/2}),
        (1, 3, 5, {4: -3*x[0]*x[15]*x[2]**2/2, 22: 3*x[0]*x[15]*x[7]**2/2}),
        (1, 3, 15, {0: -3*x[0]*x[14]**2*x[5]/2, 11: 3*x[0]*x[19]**2*x[5]/2}),
        (2, 4, 6, {11: -3*x[0]*x[11]*x[3]**2/4, 22: 3*x[0]*x[11]*x[8]**2/4}),
        (2, 4, 11, {0: -3*x[0]*x[10]**2*x[6]/4, 4: 3*x[0]*x[12]**2*x[6]/4}),
    ]
    witness_rows = (0, 4, 11, 22)
    pairs = list(combinations_with_replacement(range(21), 2))
    first_cut, second_cut = [quadratic_columns(cut, basis, pairs) for cut in cuts]
    quadratic = cokernel * first_cut.col_join(second_cut)
    assert quadratic[list(witness_rows), :].is_zero_matrix
    assert quadratic.rank() == 19
    quartics = quartic_representatives(x)

    pair_witnesses = {}
    mixed_pairs = {(0, 5): (4, 18), (1, 3): (5, 15), (2, 4): (6, 11)}
    axis = sp.eye(23)[:, 14]
    for left, right in mixed_pairs.values():
        mixed = basis[left] + basis[right]
        vector = cokernel * schur_coefficient(cuts, [mixed], sp.expand)
        assert vector in (4 * axis, -4 * axis)
    for first, second, omitted, expected in cases:
        coefficients = sp.zeros(21, 1)
        (line,) = normals[[first, second], :].nullspace()
        for index, entry in zip((0, 13, 16), line):
            coefficients[index] = x[0] * entry
        for index in groups[first] + groups[second]:
            if index != omitted:
                coefficients[index] = x[index]
        restrictions = {row: sp.expand(polynomial.subs(dict(zip(x, coefficients)),
                                                       simultaneous=True))
                        for row, polynomial in quartics.items()}
        assert {row: value for row, value in restrictions.items() if value} == expected, (first, second, omitted, restrictions, expected)
        direction = frame * coefficients
        first_blocks = [blocks(cut, direction) for cut in cuts]

        def derivative(vector):
            residuals = []
            for cut, (left, _, right) in zip(cuts, first_blocks):
                delta_left, _, delta_right = blocks(cut, vector)
                inverse = cut["inverse"]
                derivative = -left * inverse * delta_right - delta_left * inverse * right
                residuals.append(sp.Matrix(list(derivative)))
            return cokernel * sp.Matrix.vstack(*residuals)

        jacobian = sp.Matrix.hstack(*(derivative(vector) for vector in basis))
        pivot_columns = list(jacobian.rref()[1])
        pivot_rows = list(jacobian[:, pivot_columns].T.rref()[1])
        assert len(pivot_columns) == 15
        inverse = jacobian.extract(pivot_rows, pivot_columns).inv()

        lifts = [direction]
        lifts.append(normal_lift(schur_coefficient(cuts, lifts, sp.expand)))
        cubic = (cokernel * schur_coefficient(cuts, lifts, sp.expand)).applyfunc(sp.expand)
        correction = (-inverse * cubic[pivot_rows, :]).applyfunc(sp.cancel)
        assert all(sp.denom(entry).is_number for entry in correction)
        assert (cubic + jacobian[:, pivot_columns] * correction).applyfunc(sp.cancel).is_zero_matrix
        lifts[-1] += frame[:, pivot_columns] * correction
        lifts.append(normal_lift(schur_coefficient(cuts, lifts, sp.expand)))

        quartic = (cokernel * schur_coefficient(cuts, lifts, sp.expand)).applyfunc(sp.expand)
        correction = (-inverse * quartic[pivot_rows, :]).applyfunc(sp.cancel)
        obstruction = (quartic + jacobian[:, pivot_columns] * correction).applyfunc(sp.cancel)
        assert {row: entry for row, entry in enumerate(obstruction) if entry} == expected
        assert all(jacobian[row, :].is_zero_matrix for row in witness_rows)
        pair = (first, second)
        other_mixed = next(index for index in mixed_pairs[pair] if index != omitted)
        at_crossing = jacobian.subs(x[other_mixed], 0)
        assert at_crossing[14, :].is_zero_matrix
        assert at_crossing.rank() == 14
        assert set(expected).issubset(witness_rows)
        # Keep the product of the two squares' coordinates while killing
        # their individual squares. This tests the degree-six nilradical square.
        square_group = groups[first] if omitted in groups[first] else groups[second]
        square_variables = [x[index] for index in square_group if index != omitted]

        def reduce_squares(expression):
            polynomial = sp.Poly(expression, *square_variables)
            return sp.expand(sum(
                coefficient * sp.prod(variable**exponent
                                      for variable, exponent in zip(square_variables, exponents))
                for exponents, coefficient in polynomial.terms()
                if max(exponents) <= 1
            ))

        assert all(sp.denom(entry).is_number for entry in correction)
        lifts[-1] += frame[:, pivot_columns] * correction
        lifts = [vector.applyfunc(reduce_squares) for vector in lifts]
        lifts.append(normal_lift(schur_coefficient(cuts, lifts, reduce_squares)))
        for degree in range(5, 11):
            residual = (cokernel * schur_coefficient(cuts, lifts, reduce_squares)).applyfunc(reduce_squares)
            correction = (-inverse * residual[pivot_rows, :]).applyfunc(sp.cancel)
            assert all(sp.denom(entry).is_number for entry in correction), (first, second, degree)
            lifts[-1] += frame[:, pivot_columns] * correction.applyfunc(reduce_squares)
            lifts.append(normal_lift(schur_coefficient(cuts, lifts, reduce_squares)))

        key = (first, second)
        assert pair_witnesses.get(key, set()).isdisjoint(expected)
        pair_witnesses.setdefault(key, set()).update(expected)
    assert all(len(witnesses) == 4 for witnesses in pair_witnesses.values())
    print("Quartic obstruction and lifts through degree ten modulo the two coordinate squares verified.")


if __name__ == "__main__":
    compute()
