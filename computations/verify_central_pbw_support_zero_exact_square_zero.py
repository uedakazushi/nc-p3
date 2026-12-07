"""Verify the exact square-zero tensor and its six transverse tangent maps."""

from itertools import permutations
from pathlib import Path

import sympy as sp
from sympy.polys.rings import ring

import verify_central_pbw_obstructions as schur
import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_support_zero_obstructions import slice_data, weight
from verify_central_pbw_support_zero_reversible import signed_frame


def exact_tensor():
    s, A, B, C, m, D = sp.symbols("s A B C m D")
    field = sp.QQ.frac_field(s)
    polynomials, *_ = ring((A, B, C, m, D), field)
    table = Path(__file__).with_name("central_pbw_support_zero_square_zero_tensor.txt")
    entries = [polynomials.zero for _ in base.WORDS]
    for line in table.read_text().splitlines():
        if line.startswith("#"):
            continue
        word, formula = line.split(maxsplit=1)
        index = base.INDEX[tuple(map(int, word))]
        assert not entries[index]
        entries[index] = polynomials.from_expr(sp.sympify(
            formula, locals={str(symbol): symbol for symbol in (s, A, B, C, m, D)}
        ))
    for word, entry in zip(base.WORDS, entries):
        for monomial, coefficient in entry.items():
            assert max(monomial[:2]) <= 1
            assert coefficient.denom.as_expr().subs(s, 0) != 0
            assert 2 * (sum(monomial[2:]) - sum(monomial[:2])) == word.count(1) + word.count(2) - 2
    return s, field, polynomials, entries


def check_cut(cut, s, field, polynomials, entries):
    """Check the Schur residual modulo the coordinate squares and degree 12."""
    zero = (0,) * 5

    def reduce(element):
        return polynomials.from_dict({
            monomial: coefficient for monomial, coefficient in element.items()
            if max(monomial[:2]) <= 1 and sum(monomial) <= 11
        })

    left, right = cut["left"], cut["right"]
    matrix = [[polynomials.zero for _ in range(16)] for _ in range(16)]
    for word, coefficient in zip(base.WORDS, entries):
        row = 4 * word[left[0]] + word[left[1]]
        column = 4 * word[right[0]] + word[right[1]]
        matrix[row][column] = coefficient
    rows = cut["rows"] + [i for i in range(16) if i not in cut["rows"]]
    columns = cut["cols"] + [i for i in range(16) if i not in cut["cols"]]
    matrix = [[matrix[i][j] for j in columns] for i in rows]
    for index in range(6):
        pivot_row = next(row for row in range(index, 6) if field.to_sympy(
            matrix[row][index].get(zero, field.zero)).subs(s, 0) != 0)
        matrix[index], matrix[pivot_row] = matrix[pivot_row], matrix[index]
        pivot = matrix[index][index]
        constant = pivot[zero]
        tail = 1 - pivot / constant
        inverse = polynomials.one
        for _ in range(11):
            inverse = 1 + reduce(tail * inverse)
        inverse /= constant
        assert reduce(pivot * inverse) == polynomials.one
        for row in range(index + 1, 16):
            multiplier = reduce(matrix[row][index] * inverse)
            for column in range(index + 1, 16):
                matrix[row][column] = reduce(
                    matrix[row][column] - multiplier * matrix[index][column]
                )
    assert all(not matrix[i][j] for i in range(6, 16) for j in range(6, 16))


def check_transverse_maps(s, field, entries, tangent):
    zero = (0,) * 5
    constants = [field.to_sympy(entry.get(zero, field.zero)) for entry in entries]
    point = sp.Matrix([coefficient.subs(s, 0) for coefficient in constants])
    symmetric = signed_frame(point)
    assert symmetric == sp.Matrix([int(len(set(word)) == 4) for word in base.WORDS])
    orbit = schur.orbit_matrix(point)
    frame = orbit.row_join(sp.Matrix.hstack(*tangent))
    rows = list(frame.T.rref()[1])
    inverse = frame[rows, :].inv()
    columns = [sp.Matrix([sp.diff(coefficient, s).subs(s, 0)
                          for coefficient in constants])]
    for monomial in sp.eye(5).tolist():
        columns.append(sp.Matrix([
            field.to_sympy(entry.get(tuple(monomial), field.zero)).subs(s, 0)
            for entry in entries
        ]))
    directions = signed_frame(sp.Matrix.hstack(*columns))

    planes = {
        4: ((1, 9), (17, 18, 20), -8, -4),
        18: ((17, 20), (1, 4, 9), -8, -4),
        5: ((2, 7), (14, 15, 19), 4, -4),
        15: ((14, 19), (2, 5, 7), 4, -4),
        6: ((3, 8), (10, 11, 12), 4, 8),
        11: ((10, 12), (3, 6, 8), 4, 8),
    }
    seen = set()
    for permutation in permutations(range(4)):
        indices = [base.INDEX[tuple(permutation[i] for i in word)] for word in base.WORDS]
        permuted = signed_frame(directions[indices, :])
        coordinates = inverse * permuted[rows, :]
        assert frame * coordinates == permuted
        image = coordinates[-21:, :]
        for label, (nil, active, u, w) in planes.items():
            line = sp.zeros(21, 1)
            line[0], line[13], line[16] = 1, u, w
            expected = line.row_join(sp.eye(21)[:, (*nil, *active)])
            if expected.row_join(image).rank() != 6:
                continue
            assert image.rank() == 6
            for index in nil:
                assert [i for i, value in enumerate(image[index, :]) if value] in ([1], [2])
            seen.add(label)
    assert seen == set(planes)


def check_ore_background(s, field, entries):
    constants = sp.Matrix([field.to_sympy(entry.get((0,) * 5, field.zero))
                           for entry in entries])
    symmetric = signed_frame(constants)
    parameter = 1 + s / 2
    exponents = {
        (0, 1): (3, 1, 1), (0, 2): (-3, -1, -1), (0, 3): (0, -2, 0),
        (1, 2): (-3, 1, 1), (1, 3): (0, 0, 2), (2, 3): (0, -4, -2),
    }
    shifts = ((0, 0, 0, 0), (0, -2, 2, -2), (0, -2, 2, 0))
    for (i, j), powers in exponents.items():
        assert all(power - powers[0] == shift[j] - shift[i]
                   for power, shift in zip(powers, shifts))
    for word, coefficient in zip(base.WORDS, symmetric):
        if len(set(word)) != 4:
            assert coefficient == 0
            continue
        assert coefficient.subs(s, 0) == 1
        for index in range(3):
            first, second = word[index:index + 2]
            if first < second:
                swapped = word[:index] + (second, first) + word[index + 2:]
                power = exponents[first, second][index]
                assert sp.cancel(symmetric[base.INDEX[swapped]]
                                 - coefficient * parameter**power) == 0


def compute():
    s, field, polynomials, entries = exact_tensor()
    cuts, _, tangent, weights = slice_data()
    variables = [weights[index] for index in (1, 9, 17, 18, 20)]
    for word, entry in zip(base.WORDS, entries):
        for monomial in entry:
            character = tuple(sum(exponent * variable[axis]
                                  for exponent, variable in zip(monomial, variables))
                              for axis in range(3))
            assert character == weight(word)
    for cut in cuts:
        check_cut(cut, s, field, polynomials, entries)
    check_transverse_maps(s, field, entries, tangent)
    check_ore_background(s, field, entries)
    print("Exact rank-six tensor and all six square-zero tangent maps verified.")


if __name__ == "__main__":
    compute()
