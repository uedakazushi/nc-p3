#!/usr/bin/env python3
"""Verify an all-parameter monomial comparison from external relation rows.

Input: relations, symbols, unit_parameters, permutations. Supply either
bell_parameter or target_relations. The latter rebuilds both highest lines
from all480 equations before comparing them; no target coefficients are
stored in this file.
Optional diagonal_base, diagonal_exponents (four rows of four integers),
and tensor_scalar additionally check explicit monomial basis matrices.
The source and any external target are assumed standard AS over their
entire allowed parameter loci.
Its top tensor is rebuilt from all480 intersection equations. A Smith
normal form solves the diagonal-torus comparison after the supplied four
permutations. Every denominator and nonzero coefficient must be a Laurent
unit, so no additional parameter value is excluded. Root choices exist in
the algebraically closed characteristic-zero field; no private rows or
source tensor are printed or retained by this verifier.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.matrices.normalforms import smith_normal_decomp

from verify_split_spectral_line import line_tensor, multiply, torus, A

K = sp.QQ.algebraic_field(sp.I, sp.sqrt(2))
WORDS = list(product(range(4), repeat=4))


def certificate(path):
    data = json.loads(Path(path).read_text())
    symbols = [sp.Symbol(x) for x in data.get('symbols', [])]
    units = set(data.get('unit_parameters', []))
    assert units <= {str(x) for x in symbols}
    field = K.frac_field(*symbols) if symbols else K

    def parse(value):
        x = sp.sympify(value)
        assert not x.has(sp.Float)
        field.from_sympy(x)
        return x

    def unit(value):
        value = sp.cancel(value)
        assert value != 0
        for part in sp.fraction(value):
            if not symbols:
                assert K.from_sympy(part) != K.zero
                continue
            polynomial = sp.Poly(part, *symbols, domain=K)
            assert len(polynomial.terms()) == 1
            exponents, coefficient = polynomial.terms()[0]
            assert coefficient != 0
            assert all(e == 0 or str(x) in units for e, x in zip(exponents, symbols))

    def domain(matrix):
        return DM.from_Matrix(matrix).convert_to(field)

    def recover(rows):
        relations = sp.Matrix([[parse(x) for x in row] for row in rows])
        assert relations.shape == (6, 16)
        pivots = list(domain(relations).rref()[1])
        assert len(pivots) == 6
        unit(relations[:, pivots].det())
        for x in relations:
            unit(sp.fraction(sp.cancel(x))[1])
        annihilator = domain(relations).nullspace().transpose().to_Matrix()
        assert annihilator.shape == (16, 10)
        equations = []
        for position in range(3):
            outside = [j for j in range(4) if j not in (position, position+1)]
            for pair in product(range(4), repeat=2):
                for column in range(10):
                    equations.append([
                        annihilator[4*q[position]+q[position+1], column]
                        if tuple(q[j] for j in outside) == pair else 0 for q in WORDS
                    ])
        E = domain(sp.Matrix(equations))
        W = E.nullspace().transpose().to_Matrix()
        assert W.shape == (256, 1)
        W = (W/next(x for x in W if x != 0)).applyfunc(sp.cancel)
        assert (E*domain(W)).is_zero_matrix
        source = {q: x for q, x in zip(WORDS, W) if x != 0}
        for x in source.values():
            unit(x)
        return source, pivots

    source, pivots = recover(data['relations'])
    if 'target_relations' in data:
        target, target_pivots = recover(data['target_relations'])
        parameter = None
    else:
        parameter = parse(data['bell_parameter'])
        unit(parameter)
        target = line_tensor(sp.I, multiply(torus(parameter, sp.Integer(1)), A))
        target_pivots = None
    permutations = data['permutations']
    assert len(permutations) == 4
    assert all(sorted(p) == list(range(4)) for p in permutations)
    support = list(source)
    moved = [tuple(permutations[j][q[j]] for j in range(4)) for q in support]
    assert set(moved) == set(target)
    ratios = [sp.cancel(target[p]/source[q]) for q, p in zip(support, moved)]
    for ratio in ratios:
        unit(ratio)
    characters = sp.Matrix([
        [int(q[slot] == a) for slot in range(4) for a in range(3)]+[-1]
        for q in support
    ])
    diagonal, left, right = smith_normal_decomp(DM.from_Matrix(characters).convert_to(sp.ZZ))
    diagonal, left, right = [x.to_Matrix() for x in (diagonal, left, right)]
    assert left*characters*right == diagonal
    assert abs(left.det()) == abs(right.det()) == 1
    rank = characters.rank()
    transformed = [sp.cancel(sp.prod(ratio**int(left[j, k]) for k, ratio in enumerate(ratios)))
                   for j in range(len(support))]
    assert all(x == 1 for x in transformed[rank:])
    explicit = 'diagonal_exponents' in data
    if explicit:
        base = parse(data['diagonal_base'])
        scalar = parse(data['tensor_scalar'])
        unit(base)
        unit(scalar)
        exponents = data['diagonal_exponents']
        assert len(exponents) == 4 and all(len(row) == 4 for row in exponents)
        assert all(isinstance(e, int) for row in exponents for e in row)
        for q, p in zip(support, moved):
            exponent = sum(exponents[j][q[j]] for j in range(4))
            assert not field.from_sympy(base**exponent*source[q]-scalar*target[p])
    return {'field': str(field), 'all_allowed_parameters': True,
            'source_top_kernel_dimension': 1, 'support_size': len(support),
            'relation_chart': pivots, 'character_rank': rank,
            'Smith_nonzero_diagonal': [int(diagonal[j, j]) for j in range(rank)],
            'all_256_coefficients_via_torus_characters': True,
            'Bell_parameter': str(parameter) if parameter is not None else None,
            'target_top_kernel_dimension': 1 if target_pivots is not None else None,
            'target_relation_chart': target_pivots,
            'explicit_monomial_matrices_checked': explicit,
            'scope': 'Positive monomial comparison on every allowed AS fiber; no all-degree AS or component theorem is inferred from finite equations.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps({'status': 'PASS', **certificate(args.input)}, indent=2))
