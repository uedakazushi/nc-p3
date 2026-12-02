#!/usr/bin/env python3
"""Exact source support and quartic wedges at TWO rational sample models.

2026-12-03 / v2. Two sample models; the quartic Jacobian bound is uniform
in their centres. No parameter-uniform assertion is made.
Run with the canonical computations directory in PYTHONPATH.
No stored kernels, pickle files, numerical ranks or finite-field ranks are used.
"""
from __future__ import annotations

import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_nontriangular_infinite_source as source
import verify_cubic_cone_genus_two_nontriangular_infinite_sample_hilbert as hilbert


def primitive(expr, variables):
    return sp.Poly(expr, *variables, domain=sp.QQ).clear_denoms()[1].primitive()[1].as_expr()


def relation_operator(inputs, generators, source_variables, degree):
    powers = hilbert.powers(len(inputs), degree)
    products = []
    target = set()
    for generator in generators:
        for monomial in powers:
            polynomial = generator
            for power, section in zip(monomial, inputs):
                if power:
                    polynomial *= section**power
            coefficients = polynomial.as_dict()
            products.append(coefficients)
            target.update(coefficients)
    target = sorted(target)
    operator = sp.Matrix([[coefficients.get(m, 0) for coefficients in products]
                          for m in target])
    rank, kernel = hilbert.rational_kernel(operator)
    return operator, powers, rank, kernel


def relation_matrix(kernel, powers, variables):
    monomials = [sp.prod(x**n for x, n in zip(variables, m)) for m in powers]
    width = len(powers)
    return sp.Matrix(4, kernel.cols, lambda i, j:
                     sum(kernel[width*i+n, j]*monomial
                         for n, monomial in enumerate(monomials)))


def support_bound(L, N, variables):
    """Only necessary rank conditions are used; D2 equality is not asserted."""
    a, b, c, d, e = variables
    result = {}
    for label, substitution, free, rows, columns in (
        ('e_nonzero', {e: 1}, (a, b, c, d), (0, 1), (2, 3)),
        ('e_zero_c_nonzero', {e: 0, c: 1}, (a, b, d), (1, 3), (1, 3))):
        restricted = L.subs(substitution)
        pivot = restricted.extract(rows, columns).det()
        assert pivot != 0 and not pivot.free_symbols
        equations = []
        for vector in list(restricted.columnspace()) + [N[:, j].subs(substitution) for j in range(N.cols)]:
            joined = restricted[:, columns].row_join(vector)
            for extra in set(range(4))-set(rows):
                equation = primitive(joined.extract((*rows, extra), (0, 1, 2)).det(), free)
                if equation != 0:
                    equations.append(equation)
        basis = sp.groebner(equations, *free, order='grevlex')
        polynomials = [primitive(p.as_expr(), free) for p in basis.polys]
        assert basis.is_zero_dimensional
        if label == 'e_nonzero':
            # Three linear eliminators and one squarefree quadratic in d.
            assert len(polynomials) == 4
            quadratic = [p for p in polynomials if p.free_symbols <= {d}]
            assert len(quadratic) == 1 and sp.degree(quadratic[0], d) == 2
            assert sp.discriminant(quadratic[0], d) != 0
            for variable in (a, b, c):
                assert any(p.free_symbols <= {variable, d}
                           and sp.diff(p, variable) != 0
                           and not sp.diff(p, variable).free_symbols
                           and sp.degree(p, variable) == 1
                           for p in polynomials)
            count = 2
        else:
            assert len(polynomials) == 3
            assert all(sp.Poly(p, *free).total_degree() == 1 for p in polynomials)
            assert sp.Matrix([[sp.diff(p, x) for x in free] for p in polynomials]).det() != 0
            count = 1
        result[label] = {'necessary_ideal_groebner_basis': list(map(str, polynomials)),
                         'support_cardinality_upper_bound': count,
                         'pivot_minor': str(pivot)}
    # The remaining projective charts c=e=0, d!=0 and then b!=0.
    for label, substitution, free in (
        ('e_c_zero_d_nonzero', {e: 0, c: 0, d: 1}, (a, b)),
        ('e_c_d_zero_b_nonzero', {e: 0, c: 0, d: 0, b: 1}, (a,))):
        restricted = L.subs(substitution)
        equations = [primitive(restricted.extract(rr, cc).det(), free)
                     for rr in combinations(range(4), 3)
                     for cc in combinations(range(4), 3)]
        for cc in combinations(range(4), 2):
            for j in range(N.cols):
                joined = restricted[:, cc].row_join(N[:, j].subs(substitution))
                equations += [primitive(joined.extract(rr, range(3)).det(), free)
                              for rr in combinations(range(4), 3)]
        basis = sp.groebner([p for p in equations if p != 0], *free)
        assert [p.as_expr() for p in basis.polys] == [1]
        result[label] = {'necessary_ideal': '(1)', 'support_cardinality_upper_bound': 0}
    result['remaining_point'] = '[1:0:0:0:0]'
    result['total_source_support_upper_bound'] = 4
    return result


def quartic_wedges(quartics, F, variables, centre):
    x = sp.symbols('x0:4')
    z = sp.Symbol('z')
    centre = tuple(map(sp.sympify, centre))
    evaluation = dict(zip(variables, centre))
    value = F.subs(evaluation)
    assert value != 0
    # Both sample centres have c=1. This fixes the quotient coordinates.
    assert centre[2] == 1
    free = [0, 1, 3, 4]
    change = {variables[2]: z}
    change.update({variables[i]: X+centre[i]*z for X, i in zip(x, free)})
    normalized = sp.expand(F.subs(change, simultaneous=True)/value)
    ell = []
    quad = []
    for polynomial in quartics:
        remainder = sp.Poly(sp.expand(polynomial.subs(change, simultaneous=True)
                         - polynomial.subs(evaluation)*normalized), z)
        assert remainder.degree() <= 3
        ell.append(remainder.coeff_monomial(z**3))
        quad.append(remainder.coeff_monomial(z**2))
    wedges = [sp.expand(ell[i]*quad[j]-ell[j]*quad[i])
              for i, j in combinations(range(4), 2)]
    cube_monomials = [sp.prod(x**n for x, n in zip(x, m)) for m in hilbert.powers(4, 3)]
    WM = sp.Matrix([[sp.Poly(f, *x).coeff_monomial(mon) for mon in cube_monomials]
                    for f in wedges])
    EM = sp.Matrix([[sp.Poly(f, *x).coeff_monomial(v) for v in x] for f in ell])
    ell_rank = EM.to_DM().convert_to(sp.QQ).rank()
    wedge_rank = WM.to_DM().convert_to(sp.QQ).rank()
    assert ell_rank == 3 and wedge_rank == 6
    return {'centre': list(map(str, centre)), 'det_L_at_centre': str(value),
            'leading_linear_rank': ell_rank, 'cubic_wedge_rank': wedge_rank}


def quartic_image_quadric(quartics, variables):
    """Exact identity of the five quartics, not just its value at a centre."""
    polynomials = [sp.Poly(p, *variables, domain=sp.QQ) for p in quartics]
    pairs = list(combinations_with_replacement(range(5), 2))
    products = [(polynomials[i]*polynomials[j]).as_dict() for i, j in pairs]
    monomials = sorted(set().union(*(p.keys() for p in products)))
    operator = sp.Matrix([[p.get(m, 0) for p in products] for m in monomials])
    rank, relation = hilbert.rational_kernel(operator)
    assert rank == 14 and relation.cols == 1
    target = sp.symbols('Z0:5')
    quadric = sum(relation[n, 0]*target[i]*target[j] for n, (i, j) in enumerate(pairs))
    hessian = sp.hessian(quadric, target)
    assert hessian.rank() == 5
    jacobian = sp.Matrix([[sp.diff(p, x) for x in variables] for p in quartics])
    assert jacobian.to_DM().convert_to(sp.QQ.poly_ring(*variables)).det() == 0
    # Euler gives the radial image at every centre with H(C)!=0.
    assert (jacobian*sp.Matrix(variables)-4*sp.Matrix(quartics)).applyfunc(sp.expand).is_zero_matrix
    return {'symmetric_square_operator_shape': list(operator.shape),
            'symmetric_square_rank': rank,
            'quadratic_relation_dimension': relation.cols,
            'quadratic_relation_rank': 5,
            'quartic_jacobian_determinant_identically_zero': True,
            'Euler_identity_checked': True,
            'leading_linear_rank_upper_bound_all_centres_off_quartic_base_locus': 3}


def ordinary_quadrics(data, centre):
    x = sp.symbols('x0:4')
    free = [0, 1, 3, 4]
    inputs = [data['inputs'][i]-sp.sympify(centre[i])*data['inputs'][2]
              for i in free]
    O, powers, rank, kernel = relation_operator(inputs, data['kernel'], data['source_variables'], 2)
    assert kernel.cols == 4
    N = relation_matrix(kernel, powers, x)
    tvars = sp.symbols('T0:16')
    T = sp.Matrix(4, 4, tvars)
    skew = T*N-(T*N).T
    monomials = [sp.prod(x**n for x, n in zip(x, m)) for m in hilbert.powers(4, 2)]
    symmetrizer_operator = sp.Matrix([
        [sp.Poly(skew[i,j], *x).coeff_monomial(mon).diff(t) for t in tvars]
        for i, j in combinations(range(4), 2) for mon in monomials])
    _, symmetrizers = hilbert.rational_kernel(symmetrizer_operator)
    assert symmetrizers.cols == 1
    T = sp.Matrix(4, 4, symmetrizers[:, 0])
    determinant = T.det()
    assert determinant != 0
    symmetric = T*N
    assert symmetric == symmetric.T
    entries = sp.Matrix([[sp.Poly(symmetric[i,j], *x).coeff_monomial(mon) for mon in monomials]
                         for i, j in combinations_with_replacement(range(4), 2)])
    entry_rank = entries.to_DM().convert_to(sp.QQ).rank()
    pa = {x[0]: 1, x[1]: 0, x[2]: 0, x[3]: 0}
    value_rank = N.subs(pa).rank()
    expected = (9, 0) if tuple(centre) == (0, 0, 1, 0, 0) else (10, 1)
    assert (entry_rank, value_rank) == expected
    return {'ordinary_quadratic_operator_shape': list(O.shape),
            'ordinary_quadratic_kernel_dimension': kernel.cols,
            'constant_symmetrizer_dimension': symmetrizers.cols,
            'symmetrizer_invertible': True,
            'symmetric_ten_entry_rank': entry_rank,
            'ordinary_relation_evaluation_rank_at_projected_Pa': value_rank}


def verify(kind):
    raw = source.model(kind)
    sub = {source.r: sp.Integer(1), source.tau: sp.Integer(2), source.h: sp.Integer(5), source.u: sp.Integer(3)}
    sub[source.w if kind == 'node' else source.v] = sp.Integer(7 if kind == 'node' else 11)
    inputs = [sp.Poly(f.subs(sub, simultaneous=True), *raw['source_variables'], domain=sp.QQ)
              for f in raw['inputs']]
    kernel = [sp.Poly(f.subs(sub, simultaneous=True), *raw['source_variables'], domain=sp.QQ)
              for f in raw['old_kernel']]
    data = dict(raw, inputs=inputs, kernel=kernel)
    Y = raw['variables']
    L = source.linear_relations(kind).subs(sub, simultaneous=True)
    O, powers, rank, basis = relation_operator(inputs, kernel, raw['source_variables'], 2)
    assert basis.cols == 24
    N = relation_matrix(basis, powers, Y)
    source_bound = support_bound(L, N, Y)
    print('PASS', kind, 'D2 necessary support has at most four points.', flush=True)
    O4, powers4 = hilbert.substitution_operator(inputs, raw['source_variables'], 4)
    _, basis4 = hilbert.rational_kernel(O4)
    assert basis4.cols == 5
    monomials = [sp.prod(x**n for x, n in zip(Y, m)) for m in powers4]
    quartics = [sum(basis4[i,j]*monomials[i] for i in range(len(monomials))) for j in range(5)]
    image_quadric = quartic_image_quadric(quartics, Y)
    print('PASS', kind, 'quartic image lies on a nonsingular quadric; Jacobian determinant zero.', flush=True)
    F = L.to_DM().convert_to(sp.QQ.poly_ring(*Y)).det().as_expr()
    Fpoly = sp.Poly(F, *Y)
    coordinate = basis4.gauss_jordan_solve(sp.Matrix([Fpoly.coeff_monomial(mon) for mon in monomials]))[0]
    removed = next(i for i, c in enumerate(coordinate) if c != 0)
    generators = [g for i, g in enumerate(quartics) if i != removed]
    results = []
    for centre in ((0, 0, 1, 0, 0), (1, 2, 1, 5, 7)):
        result = quartic_wedges(generators, F, Y, centre)
        result.update(ordinary_quadrics(data, centre))
        results.append(result)
        print('PASS', kind, centre, 'wedge rank 6; ten-entry rank', result['symmetric_ten_entry_rank'], flush=True)
    return {'kind': kind, 'parameter_substitution': {str(k): str(v) for k,v in sub.items()},
            'source_support_bound': source_bound,
            'quartic_image': image_quadric, 'centres': results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = [verify(kind) for kind in ('node', 'cusp')]
    if args.json:
        args.json.write_text(json.dumps({'date': '2026-12-03', 'version': 2,
             'scope': 'two rational models; all-centre Jacobian bound and two-centre explicit matrices; not all parameters',
             'arithmetic': 'exact QQ, original polynomial coefficients, no cache',
             'samples': results}, ensure_ascii=False, indent=2)+'\n')


if __name__ == '__main__':
    main()
