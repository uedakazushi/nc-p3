#!/usr/bin/env python3
"""Universal cyclic-tensor checks for scalar-quarter nilpotent actions.

No AS4 coefficient table is an input or output. Over Q(i), reconstruct
the entire primitive cyclic eigenspace and the kernel of the indicated
nilpotent derivation. For Jordan4 its top possible weight6 is absent.
For Jordan22 the highest weight2 has dimension6; the block Pfaffians
span every quadratic in its six coordinates. The accompanying proof
supplies the growth/AS obstruction. Conjugation covers the other sign.
"""
import itertools
import json

import sympy as sp
from sympy.polys.matrices import DomainMatrix

WORDS = list(itertools.product(range(4), repeat=4))
INDEX = {word: j for j, word in enumerate(WORDS)}
FIELD = sp.QQ_I


def primitive_columns():
    seen = set()
    columns = []
    for word in WORDS:
        if word in seen:
            continue
        orbit = []
        current = word
        while current not in orbit:
            orbit.append(current)
            current = current[-1:] + current[:-1]
        seen.update(orbit)
        if len(orbit) != 4:
            continue
        column = [FIELD.zero] * 256
        for j, current in enumerate(orbit):
            column[INDEX[current]] = FIELD.from_sympy((-sp.I)**j)
        columns.append(column)
    assert len(columns) == 60
    return columns


def invariant_weights(lowering, weights):
    columns = primitive_columns()
    blocks = {}
    for column in columns:
        degree = {sum(weights[x] for x in w)
                  for w, value in zip(WORDS, column) if value}
        assert len(degree) == 1
        blocks.setdefault(degree.pop(), []).append(column)
    result = {}
    for degree, columns in sorted(blocks.items()):
        images = [[FIELD.zero] * len(columns) for _ in WORDS]
        for j, column in enumerate(columns):
            for word, value in zip(WORDS, column):
                if not value:
                    continue
                for slot, letter in enumerate(word):
                    if letter in lowering:
                        moved = word[:slot] + (lowering[letter],) + word[slot+1:]
                        images[INDEX[moved]][j] += value
        action = DomainMatrix(images, (256, len(columns)), FIELD).to_sparse()
        kernel = action.nullspace().transpose()
        if kernel.shape[1]:
            basis = DomainMatrix(columns, (len(columns), 256), FIELD).transpose()
            result[degree] = (basis * kernel).to_Matrix()
    return result


def certificate():
    regular = invariant_weights({1: 0, 2: 1, 3: 2}, [0, 1, 2, 3])
    assert all(degree < 6 for degree in regular)
    double = invariant_weights({1: 0, 3: 2}, [0, 1, 0, 1])
    assert max(double) == 2 and double[2].cols == 6
    parameters = sp.symbols('z0:6')
    tensor = double[2] * sp.Matrix(parameters)
    flattening = sp.Matrix(16, 16, list(tensor))
    degrees = [int(a in (1, 3)) + int(b in (1, 3))
               for a, b in itertools.product(range(4), repeat=2)]
    zero, one, two = ([j for j, d in enumerate(degrees) if d == n]
                      for n in range(3))
    block = flattening.extract(zero, two)
    middle = flattening.extract(one, one)
    assert block + block.T == sp.zeros(4)
    assert middle + middle.T == sp.zeros(8)
    pfaffians = []
    for matrix in (block, middle):
        for a, b, c, d in itertools.combinations(range(matrix.rows), 4):
            pfaffians.append(sp.expand(matrix[a, b]*matrix[c, d]
                                       - matrix[a, c]*matrix[b, d]
                                       + matrix[a, d]*matrix[b, c]))
    monomials = [parameters[a]*parameters[b]
                 for a in range(6) for b in range(a, 6)]
    coefficient_matrix = sp.Matrix([
        [sp.Poly(p, *parameters).coeff_monomial(m) for m in monomials]
        for p in pfaffians])
    exact = DomainMatrix.from_Matrix(coefficient_matrix).convert_to(FIELD)
    assert exact.rank() == 21
    pivots = exact.transpose().rref()[1]
    determinant = exact.extract(pivots, range(21)).det()
    assert determinant
    return {
        'status': 'PASS', 'field': 'Q(i)',
        'primitive_cyclic_dimension': 60,
        'jordan4_weight_dimensions': {h: m.cols for h, m in regular.items()},
        'jordan4_weight6_dimension': 0,
        'jordan22_weight_dimensions': {h: m.cols for h, m in double.items()},
        'highest_block_sizes': [4, 8, 4],
        'quadratic_pfaffian_span': 21,
        'selected_exact_minor': str(FIELD.to_sympy(determinant)),
        'conjugate_sign': 'follows by Q-automorphism i -> -i',
        'scope': 'Complete finite linear/Pfaffian calculation; AS exclusions use the stated structural growth argument.'}


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
