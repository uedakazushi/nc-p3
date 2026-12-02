#!/usr/bin/env python3
"""One-centre intrinsic-duality checks for specified five-section data.

Regenerate the 54-by-40 ordinary quadratic relation operator, irreducible
octic presentation, and 60-by-16 constant-symmetrizer obstruction over QQ.
The image-dimension Jacobian and irreducibility checks are essential: a
failure of symmetry at an arbitrary unverified projection is insufficient.
No finite-window existence, all-parameter or all-degree AS claim is made.
2026-12-02 / v1.
"""
from __future__ import annotations

import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_coefficients as c
import verify_cubic_cone_genus_two_joint_polar_special as p


def analyze(kind, gluing=None, name='generic'):
    gluing = [2, 3, 5, 7] if gluing is None else gluing
    g, _, sections, kappa = p.datum(kind, gluing)
    linear = sp.zeros(24, 20)
    for j in range(4):
        for a in range(5):
            for key, value in c.multiply(sections[a], kappa[j]).items():
                linear[p.LI[key], 5*j+a] = value
    linear_basis, linear_certificate = c.exact_kernel(linear)
    assert len(linear_basis) == 4
    centre_index = None
    for index in range(5):
        centre_matrix = sp.Matrix(4, 4, lambda i, j: linear_basis[j][5*i+index])
        centre_determinant = centre_matrix.det()
        if centre_determinant:
            centre_index = index
            break
    assert centre_index is not None, 'No invertible coordinate centre; use another explicit centre.'
    if name == 'generic':
        assert centre_index == 0
        assert centre_determinant == {'node': 3839018250, 'cusp': -147956296700}[kind]
    if name == 'jordan_quarter':
        assert kind == 'cusp' and centre_index == 1 and centre_determinant == 1226880
    input_indices = [i for i in range(5) if i != centre_index]

    # Keep the full coefficient target at the verified centre, not samples.
    pairs = list(combinations_with_replacement(range(4), 2))
    ordinary = sp.zeros(54, 40)
    for i in range(4):
        for j, (a, b) in enumerate(pairs):
            product = c.multiply(c.multiply(sections[input_indices[a]], sections[input_indices[b]]), kappa[i])
            for key, value in product.items():
                ordinary[c.OUT_INDEX[key], 10*i+j] = value
    quadratic_basis, quadratic_certificate = c.exact_kernel(ordinary)
    assert quadratic_certificate['rank'] == 36 and len(quadratic_basis) == 4
    assert ordinary * sp.Matrix.hstack(*[sp.Matrix(v) for v in quadratic_basis]) == sp.zeros(54, 4)

    x = sp.symbols('x0:4')
    N = sp.Matrix(4, 4, lambda i, j: sum(
        quadratic_basis[j][10*i+n]*x[a]*x[b]
        for n, (a, b) in enumerate(pairs)))
    variables = sp.symbols('T0:16')
    T = sp.Matrix(4, 4, variables)
    skew = T*N-(T*N).T
    symmetrizer = sp.Matrix([
        [sp.Poly(skew[i, j], x).coeff_monomial(x[a]*x[b]).diff(v)
         for v in variables]
        for i, j in combinations(range(4), 2) for a, b in pairs])
    symmetrizer_basis, symmetrizer_certificate = c.exact_kernel(symmetrizer)
    assert symmetrizer.shape == (60, 16)
    assert not symmetrizer_basis and symmetrizer_certificate['rank'] == 16

    determinant = sp.Poly(N.det(method='domain-ge'), x, domain=sp.QQ)
    _, factors = sp.factor_list(determinant)
    assert len(factors) == 1 and factors[0][1] == 1
    assert factors[0][0].total_degree() == 8

    # An exact nonzero Jacobian proves that the rational image is a surface.
    affine = [g[i].subs(c.V, 1) for i in input_indices]
    ratios = [sp.cancel(affine[j]/affine[0]) for j in (1, 2)]
    point = {c.t: 3, c.U: 2}
    assert affine[0].subs(point) != 0
    jacobian_value = sp.Matrix([
        [sp.diff(q, v).subs(point) for v in (c.t, c.U)] for q in ratios]).det()
    assert jacobian_value.is_Rational and jacobian_value != 0

    return {
        'kind': kind,
        'name': name,
        'fixed_gluing': [[str(q) for q in gluing[:2]], [str(q) for q in gluing[2:]]],
        'centre': [int(i == centre_index) for i in range(5)],
        'input_indices': input_indices,
        'linear_coefficient_shape': [24, 20],
        'linear_rank_certificate': linear_certificate,
        'centre_determinant': str(centre_determinant),
        'ordinary_quadratic_shape': [54, 40],
        'ordinary_quadratic_rank_certificate': quadratic_certificate,
        'quadratic_relation_identity': 'PASS over QQ, all 54 coefficients of four columns',
        'determinant_degree': determinant.total_degree(),
        'determinant_monomials': len(determinant.terms()),
        'irreducible_factor_degrees_over_QQ': [f.total_degree() for f, _ in factors],
        'irreducible_factor_multiplicities': [n for _, n in factors],
        'image_dimension_test': {'t': 3, 'U': 2, 'V': 1, 'Jacobian': str(jacobian_value)},
        'constant_symmetrizer_shape': [60, 16],
        'constant_symmetrizer_rank_certificate': symmetrizer_certificate,
        'constant_symmetrizer_dimension': 0,
        'conclusion': 'No symmetric integral octic presentation at any admissible actual-window centre, by intrinsic module duality.',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind', choices=('node', 'cusp', 'all'), default='all')
    parser.add_argument('--case', choices=('generic', 'jordan-quarter', 'all'), default='all')
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = []
    cases = []
    if args.case in ('generic', 'all'):
        cases.extend((kind, None, 'generic')
                     for kind in (('node', 'cusp') if args.kind == 'all' else (args.kind,)))
    if args.case in ('jordan-quarter', 'all') and args.kind in ('cusp', 'all'):
        cases.append(('cusp', [sp.Rational(1, 4), 1, 0, sp.Rational(1, 4)], 'jordan_quarter'))
    assert cases, 'The Jordan-quarter case is cuspidal.'
    for kind, gluing, name in cases:
        result = analyze(kind, gluing, name)
        results.append(result)
        print(json.dumps({key: result[key] for key in (
            'kind', 'name', 'centre', 'centre_determinant', 'ordinary_quadratic_shape',
            'determinant_degree', 'determinant_monomials', 'image_dimension_test',
            'constant_symmetrizer_shape', 'constant_symmetrizer_dimension')}, ensure_ascii=False), flush=True)
    if args.json:
        args.json.write_text(json.dumps({
            'date': '2026-12-02', 'version': 1,
            'scope': 'Specified data and a proved centre-independent criterion; not a whole-family exclusion.',
            'results': results}, indent=2, ensure_ascii=False)+'\n')
    print('PASS: selected coefficient identities, image dimension, octic irreducibility and intrinsic symmetrizer obstructions.', flush=True)


if __name__ == '__main__':
    main()
