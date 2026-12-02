#!/usr/bin/env python3
"""Exact Hilbert data at TWO rational nontriangular infinity samples only.

2026-12-03 / v1.  Reuses source.model; retains one finite root h and one
infinity before specializing r=1, tau=2, h=5.  Node: u=3,w=7.
Cusp: u=3,v=11.  No assertion is made about every parameter, double
infinity, a generic complete relation frame, or AS existence.

All ranks, kernel bases, and syzygies are computed over QQ by polynomial
substitution.  No floating arithmetic or finite-field rank is used.
"""
from __future__ import annotations

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

import sympy as sp
import cubic_cone_genus_two_nontriangular_infinite_source as source


def powers(n, degree):
    return [tuple(indices.count(i) for i in range(n))
            for indices in combinations_with_replacement(range(n), degree)]


def rational_kernel(matrix):
    """Return exact rank and a verified independent kernel column frame."""
    domain = matrix.to_DM().convert_to(sp.QQ)
    echelon, pivots = domain.rref()
    echelon = echelon.to_Matrix()
    free = [j for j in range(matrix.cols) if j not in pivots]
    basis = sp.zeros(matrix.cols, len(free))
    for column, index in enumerate(free):
        basis[index, column] = 1
        for row, pivot in enumerate(pivots):
            basis[pivot, column] = -echelon[row, index]
    assert (domain*basis.to_DM().convert_to(sp.QQ)).is_zero_matrix
    assert basis[free, :] == sp.eye(len(free))
    return len(pivots), basis


def substitution_operator(inputs, variables, degree):
    monomials = powers(len(inputs), degree)
    products = []
    target = set()
    for monomial in monomials:
        polynomial = sp.Poly(1, *variables, domain=sp.QQ)
        for exponent, section in zip(monomial, inputs):
            if exponent:
                polynomial *= section**exponent
        terms = polynomial.as_dict()
        products.append(terms)
        target.update(terms)
    target = sorted(target)
    matrix = sp.Matrix([[terms.get(monomial, 0) for terms in products]
                        for monomial in target])
    return matrix, monomials


def linear_syzygies(quartic_basis, quartic_monomials):
    target = powers(5, 5)
    rows = {monomial: i for i, monomial in enumerate(target)}
    matrix = sp.zeros(len(target), 5*quartic_basis.cols)
    for index, monomial in enumerate(quartic_monomials):
        for generator in range(quartic_basis.cols):
            coefficient = quartic_basis[index, generator]
            if not coefficient:
                continue
            for variable in range(5):
                product = list(monomial)
                product[variable] += 1
                matrix[rows[tuple(product)], 5*generator+variable] += coefficient
    rank, basis = rational_kernel(matrix)
    return {'multiplication_matrix_shape': list(matrix.shape),
            'rank_of_S1_times_I4': rank,
            'linear_syzygy_dimension': basis.cols,
            'exact_syzygy_frame_checked': True}


def verify(kind):
    data = source.model(kind)
    substitutions = {source.r: sp.Integer(1), source.tau: sp.Integer(2),
                     source.h: sp.Integer(5), source.u: sp.Integer(3)}
    substitutions[source.w if kind == 'node' else source.v] = sp.Integer(7 if kind == 'node' else 11)
    inputs = [sp.Poly(section.subs(substitutions, simultaneous=True),
                      *data['source_variables'], domain=sp.QQ)
              for section in data['inputs']]
    result = {'kind': kind, 'scope': 'this rational sample only; one finite root and one infinity',
              'parameters': {str(key): str(value) for key, value in substitutions.items()},
              'input_relations': {}}
    for degree in (2, 3, 4):
        operator, monomials = substitution_operator(inputs, data['source_variables'], degree)
        rank, basis = rational_kernel(operator)
        expected = 5 if degree == 4 else 0
        assert basis.cols == expected, (kind, degree, rank, basis.cols)
        result['input_relations'][str(degree)] = {
            'operator_shape': list(operator.shape), 'exact_rank': rank,
            'kernel_dimension': basis.cols, 'exact_kernel_frame_checked': True}
        if degree == 4:
            result['quartic_linear_syzygies'] = linear_syzygies(basis, monomials)
            assert result['quartic_linear_syzygies']['linear_syzygy_dimension'] == 2
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = []
    for kind in ('node', 'cusp'):
        result = verify(kind)
        results.append(result)
        count = result['quartic_linear_syzygies']['linear_syzygy_dimension']
        print(f'PASS {kind} rational sample: (dim I2, dim I3, dim I4)=(0,0,5); '
              f'linear syzygies among I4: {count}.', flush=True)
    output = {'date': '2026-12-03', 'version': 1, 'arithmetic': 'exact QQ',
              'claim_scope': 'Two specified rational samples only; no full-family assertion.',
              'samples': results}
    if args.json:
        args.json.write_text(json.dumps(output, ensure_ascii=False, indent=2)+'\n')


if __name__ == '__main__':
    main()
