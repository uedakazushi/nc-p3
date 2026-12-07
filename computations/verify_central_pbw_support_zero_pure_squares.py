"""Check lifts on the three planes with both mixed coordinates zero."""

import sympy as sp

from verify_central_pbw_support_zero_cubic import blocks, schur_coefficient
from verify_central_pbw_support_zero_obstructions import slice_data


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
    mixed = sp.symbols("b c")
    zero_mixed = dict.fromkeys(mixed, 0)
    cases = [(0, 5, (4, 18), -4), (1, 3, (5, 15), 4), (2, 4, (6, 11), -4)]
    for first, second, omitted, quartic_sign in cases:
        coefficients = sp.zeros(21, 1)
        (line,) = normals[[first, second], :].nullspace()
        for index, entry in zip((0, 13, 16), line):
            coefficients[index] = x[0] * entry
        for index in groups[first] + groups[second]:
            if index not in omitted:
                coefficients[index] = x[index]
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
        assert len(pivot_columns) == 14
        inverse = jacobian.extract(pivot_rows, pivot_columns).inv()

        lifts = [direction]
        lifts.append(normal_lift(schur_coefficient(cuts, lifts, sp.expand)))
        cubic = (cokernel * schur_coefficient(cuts, lifts, sp.expand)).applyfunc(sp.expand)
        correction = (-inverse * cubic[pivot_rows, :]).applyfunc(sp.cancel)
        assert all(sp.denom(entry).is_number for entry in correction)
        assert (cubic + jacobian[:, pivot_columns] * correction).applyfunc(sp.cancel).is_zero_matrix
        lifts[-1] += frame[:, pivot_columns] * correction
        lifts[-1] += frame[:, list(omitted)] * sp.Matrix(mixed)
        lifts.append(normal_lift(schur_coefficient(cuts, lifts, sp.expand)))

        for order in range(4,11):
            residual = (cokernel * schur_coefficient(cuts, lifts, sp.expand)).applyfunc(sp.expand)
            correction = (-inverse * residual[pivot_rows, :]).applyfunc(sp.cancel)
            obstruction = (residual + jacobian[:, pivot_columns] * correction).applyfunc(sp.cancel)
            expected = quartic_sign * mixed[0] * mixed[1] if order == 4 else 0
            assert obstruction == expected * sp.eye(23)[:, 14]
            correction = correction.subs(zero_mixed)
            assert all(sp.denom(entry).is_number for entry in correction)
            if order == 4:
                lifts = [vector.subs(zero_mixed) for vector in lifts]
            lifts[-1] += frame[:, pivot_columns] * correction
            lifts.append(normal_lift(schur_coefficient(cuts, lifts, sp.expand)))
    print("Universal lifts through degree ten verified on the three remaining planes.")


if __name__ == "__main__":
    compute()
