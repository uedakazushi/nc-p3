"""Test ordinary products and symmetric identities on four triangle cut pencils.

Run alongside verify_sectional_seventeen_matched_five_symmetric_flag_obstructions.py.
All linear algebra and interpolation are exact over F_1009.
"""
from random import Random

from flint import nmod_mat, nmod_poly

import verify_sectional_seventeen_matched_five_symmetric_flag_obstructions as flags


PRIME = flags.prime
# Positive a designates the projective affine factor T+a in the displayed gcd.
LAYOUT_FACTORS = {
    0: (142, 405, 872, 938),
    1: (142, 405, 872, 938),
    3: (142, 872, 938, 951),
    4: (142, 278, 872, 938),
}


def pencil_values(layout):
    inputs, kernel = flags.data(*layout)
    tangent = (3, 1) if layout[1] else (0, 1)
    centres = [flags.b1, flags.b2, flags.b3]
    jets = [(point, direction, 1)
            for point, direction in zip(centres, ((1, 2), (1, 4), tangent))]
    cubics = flags.linear_system(3, flags.values(centres) + jets)
    second_cut = sum(weight * cubic for weight, cubic in zip((11, 31, 7, -19), cubics))
    second_input = (flags.y - 5 * flags.x) * second_cut
    evaluate = flags.sp.lambdify((flags.x, flags.y), inputs + [second_input] + kernel, "math")
    return [tuple(int(value) % PRIME for value in evaluate(x, y)) for x, y in flags.test_points]


def evaluation_matrices(values, parameter):
    """The two matrices have respectively 16 and 100 columns; None denotes infinity."""
    ordinary = []
    symmetric = []
    for f0, f1, f2, f3, second, *old in values:
        varying = second if parameter is None else (f3 + parameter * second) % PRIME
        inputs = (f0, f1, f2, varying)
        ordinary.append([f * w % PRIME for f in inputs for w in old])
        quadrics = [inputs[i] * inputs[j] % PRIME for i, j in flags.pairs]
        block = [[0] * 100 for _ in range(4)]
        for slot, (i, j) in enumerate(flags.pairs):
            start = 10 * slot
            block[i][start:start+10] = [q * old[j] % PRIME for q in quadrics]
            if i != j:
                block[j][start:start+10] = [q * old[i] % PRIME for q in quadrics]
        symmetric.extend(block)
    return ordinary, symmetric


def independent_rows(matrix, order, expected_rank):
    transpose = nmod_mat([matrix[i] for i in order], PRIME).transpose()
    echelon, rank = transpose.rref()
    assert rank == expected_rank
    return [order[next(j for j in range(echelon.ncols()) if echelon[i, j])]
            for i in range(rank)]


def determinant(matrix, row_ids):
    return int(nmod_mat([matrix[i] for i in row_ids], PRIME).det())


def interpolate(values):
    """Newton interpolation on 0,...,d, using successive forward differences."""
    differences = list(values)
    polynomial = nmod_poly([], PRIME)
    basis = nmod_poly([1], PRIME)
    for i in range(len(values)):
        polynomial += basis * differences[0]
        basis *= nmod_poly([-i, 1], PRIME) * pow(i + 1, -1, PRIME)
        differences = [(b - a) % PRIME for a, b in zip(differences, differences[1:])]
    return polynomial


def check_layout(index, factors):
    values = pencil_values(flags.layouts[index])
    ordinary, symmetric = evaluation_matrices(values, 0)
    ordinary_rows = independent_rows(ordinary, list(range(len(ordinary))), 16)
    row_sets = []
    for seed in range(4):
        order = list(range(len(symmetric)))
        if seed:
            Random(seed).shuffle(order)
        row_sets.append(independent_rows(symmetric, order, 100))

    ordinary_samples = []
    symmetric_samples = [[] for _ in row_sets]
    for parameter in range(52):
        ordinary, symmetric = evaluation_matrices(values, parameter)
        if parameter <= 5:
            ordinary_samples.append(determinant(ordinary, ordinary_rows))
        for rows, samples in zip(row_sets, symmetric_samples):
            samples.append(determinant(symmetric, rows))

    quartic = interpolate(ordinary_samples[:5])
    assert quartic.degree() == 4 and int(quartic(5)) == ordinary_samples[5]
    minors = [interpolate(values[:51]) for values in symmetric_samples]
    for poly, samples in zip(minors, symmetric_samples):
        assert poly.degree() == 50 and int(poly(51)) == samples[51]
    gcd = minors[0]
    for other in minors[1:]:
        gcd = gcd.gcd(other)

    expected = nmod_poly([1], PRIME)
    for a in factors:
        expected *= nmod_poly([a, 1], PRIME)
    assert len(set(factors)) == len(factors) == 4
    assert quartic == expected * int(quartic[4])
    assert gcd == expected * int(gcd[4])
    ordinary, symmetric = evaluation_matrices(values, None)
    assert determinant(ordinary, ordinary_rows) and all(determinant(symmetric, rows) for rows in row_sets)
    # Direct checks also identify every root with genuine ordinary rank loss.
    for a in factors:
        ordinary, symmetric = evaluation_matrices(values, -a)
        assert nmod_mat(ordinary, PRIME).rank() == 15
        assert nmod_mat(symmetric, PRIME).rank() == 99
    print(f"layout {index+1}: ordinary quartic = symmetric gcd = {expected}")


if __name__ == "__main__":
    for idx, factors in LAYOUT_FACTORS.items():
        check_layout(idx, factors)
