#!/usr/bin/env python3
"""Exact four-position comparison of externally supplied cyclotomic tensors.

Input: cyclotomic_order, root_symbol, source/target (256 entries), permutations.
No source table is included or printed. Both adjacent ranks and all character
relations are checked over Q(zeta_n). A saturated integer character kernel,
computed by Smith decomposition, certifies existence of nonzero diagonal
multipliers over an algebraically closed characteristic-zero field. This is a
positive tensor comparison; all-degree AS regularity is a separate input.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.matrices.normalforms import smith_normal_decomp

WORDS = tuple(product(range(4), repeat=4))
INDEX = {q: j for j, q in enumerate(WORDS)}


def certificate(data):
    symbol = sp.Symbol(data['root_symbol'])
    polynomial = sp.cyclotomic_poly(data['cyclotomic_order'], symbol)
    root = sp.CRootOf(polynomial, 0)
    field = sp.QQ.algebraic_field(root)

    def parse(value):
        expression = sp.sympify(value, locals={str(symbol): symbol})
        assert not expression.has(sp.Float)
        numerator, denominator = map(lambda x: sp.Poly(x, symbol, domain=sp.QQ),
                                     sp.fraction(sp.cancel(expression)))
        def evaluate(poly):
            result = field.zero
            for coefficient in poly.all_coeffs():
                result = result*field.unit + field.convert(coefficient)
            return result
        return evaluate(numerator)/evaluate(denominator)

    def matrix(rows):
        return DM(rows, (len(rows), len(rows[0])), field).to_sparse()

    tensors = [[parse(value) for value in data[name]] for name in ('source', 'target')]
    assert all(len(tensor) == 256 for tensor in tensors)
    for tensor in tensors:
        for order in ((0, 1, 2, 3), (1, 2, 3, 0)):
            entries = [tensor[INDEX[tuple(q[order.index(j)] for j in range(4))]] for q in WORDS]
            assert matrix([entries[j:j+16] for j in range(0, 256, 16)]).rank() == 6
    source, target = tensors
    if 'split_limit' in data:
        colors = data['split_limit']['colors']
        assert len(colors) == 4 and sorted(colors) == [0, 0, 1, 1]
        limit = [parse(value) for value in data['split_limit']['tensor']]
        assert len(limit) == 256
        degrees = {sum(colors[a] for a in q) for q, value in zip(WORDS, source) if value}
        assert degrees == {2, 4}
        assert limit == [value if sum(colors[a] for a in q) == 2 else field.zero
                         for q, value in zip(WORDS, source)]
    support = tuple(q for q, value in zip(WORDS, source) if value)
    permutations = data['permutations']
    assert len(permutations) == 4 and all(sorted(p) == list(range(4)) for p in permutations)
    moved = [tuple(permutations[j][q[j]] for j in range(4)) for q in support]
    assert set(moved) == {q for q, value in zip(WORDS, target) if value}
    characters = sp.Matrix([[int(q[slot] == letter) for q in support]
                            for slot, letter in product(range(4), repeat=2)])
    diagonal, left, right = smith_normal_decomp(DM.from_Matrix(characters).convert_to(sp.ZZ))
    diagonal, left, right = [x.to_Matrix() for x in (diagonal, left, right)]
    assert left*characters*right == diagonal
    assert abs(left.det()) == abs(right.det()) == 1
    rank = characters.rank()
    ratios = [target[INDEX[p]]/source[INDEX[q]] for q, p in zip(support, moved)]
    for column in range(rank, right.cols):
        value = field.one
        for row, ratio in enumerate(ratios):
            value *= ratio**int(right[row, column])
        assert value == field.one
    result = {'field': 'Q(zeta_%s)' % data['cyclotomic_order'],
              'support_size': len(support), 'all_256_coefficients': True,
              'character_rank': rank, 'saturated_kernel_rank': len(support)-rank,
              'nonzero_Smith_factors': [int(diagonal[j, j]) for j in range(rank)]}
    if 'split_limit' in data:
        result['two_color_polynomial_degeneration'] = [2, 4]
    if 'prime' in data:
        from verify_external_finite_window import linear_certificate
        prime, residue = data['prime'], data['root_residue']
        assert int(polynomial.subs(symbol, residue)) % prime == 0
        def reduce(value):
            answer = 0
            for coefficient in value.to_list():
                answer = (answer*residue + int(coefficient.numerator)*
                          pow(int(coefficient.denominator), -1, prime)) % prime
            return answer
        result['modular_source_bounds'] = linear_certificate(
            {'prime': prime, 'tensor': [reduce(value) for value in source]})
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps({'status': 'PASS', **certificate(json.loads(Path(args.input).read_text()))}, indent=2))
