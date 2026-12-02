#!/usr/bin/env python3
"""One-centre intrinsic-duality checks for specified five-section data.

Regenerate the 54-by-40 ordinary quadratic relation operator, irreducible
octic presentation, and 60-by-16 constant-symmetrizer obstruction over QQ
and QQ(sqrt(2)).  The latter uses a finite-field irreducibility certificate
for a degree-preserving line section, not multivariate numerical factoring.
The image-dimension Jacobian and irreducibility checks are essential: a
failure of symmetry at an arbitrary unverified projection is insufficient.
No finite-window existence, all-parameter or all-degree AS claim is made.
2026-12-02 / v2.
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


def _analyze_quadratic_node(off_diagonal):
    """Common exact check for scalar and Jordan 2*lambda**2=1 data.

    Compute at sqrt(2)/2 over its quadratic number field.  Conjugation
    gives the negative parameter.  The prime (1009, sqrt(2)-439) and an
    explicit affine line certify octic irreducibility by Gauss's lemma.
    No global mutation of the shared rational coefficient algebra occurs.
    """
    import flint

    assert off_diagonal in (0, 1)
    sqrt2 = sp.sqrt(2)
    field = sp.QQ.algebraic_field(sqrt2)
    family = 'jordan' if off_diagonal else 'scalar'
    certificate = ({
        'centre_determinant': (-72079+50979*sqrt2)/150622,
        'slopes': [327, 3, 516, 139], 'intercepts': [684, 267, 343, 304],
        'coefficients': [368, 304, 256, 289, 216, 728, 3, 33, 863],
    } if off_diagonal else {
        'centre_determinant': (-2136+1507*sqrt2)/93248,
        'slopes': [486, 339, 923, 715], 'intercepts': [563, 348, 210, 91],
        'coefficients': [986, 392, 183, 38, 569, 835, 990, 709, 974],
    })

    def field_matrix(matrix):
        return matrix.to_DM(extension=True).convert_to(field)

    def normalized(vector):
        values = [field.from_sympy(sp.expand(q)) for q in vector]
        first = next((q for q in values if q), field.one)
        return [field.to_sympy(q/first) for q in values]

    def kernel(matrix):
        exact = field_matrix(matrix)
        raw = exact.nullspace().to_Matrix()
        basis = [normalized(raw.row(i)) for i in range(raw.rows)]
        _, pivots = exact.rref()
        assert len(pivots)+len(basis) == matrix.cols
        if basis:
            assert exact.matmul(field_matrix(sp.Matrix(basis).T)).is_zero_matrix
        return basis, {'rank': len(pivots),
                       'method': 'Exact row reduction over QQ(sqrt(2))',
                       'pivot_columns': list(pivots)}

    # The same five linear conditions as p.datum, with a number-field
    # normalization in place of the primitive-integer normalization.
    t, U, V = c.t, c.U, c.V
    z = sp.symbols('a0 a1 b0 b1 b2 b3 d0 d1 d2 d3')
    a0, a1, b0, b1, b2, b3, d0, d1, d2, d3 = z
    parameter = sqrt2/2
    f = ((a0+a1*t)*U**2+(b0+b1*t+b2*t**2+b3*t**3)*U*V
         +t*(d0+d1*t+d2*t**2+d3*t**3)*V**2)
    equations = [b3-parameter*b0-off_diagonal*d0, d3-parameter*d0,
                 f.subs({t: 2, U: 0, V: 1}),
                 f.subs({t: 2, U: 1, V: 1}),
                 d0+d1+d2+d3-a0-a1]
    constraints = sp.Matrix([[sp.diff(e, q) for q in z] for e in equations])
    base = [normalized(q) for q in constraints.nullspace()]
    assert len(base) == 5
    g = [sp.expand(f.subs(dict(zip(z, q)))) for q in base]
    W = sp.Matrix([[sp.Poly(q, t, U, V).coeff_monomial(t**n*U**(2-j)*V**j)
                    for j, n in c.INPUT_KEYS] for q in g])
    sections = [{key: q for key, q in zip(c.INPUT_KEYS, W.row(i)) if q}
                for i in range(5)]
    kappa = [{(0, 0): -1, (0, 1): 1}, {(1, 0): 1, (1, 3): 1},
             {(1, 1): 1}, {(1, 2): 1}]

    linear = sp.zeros(24, 20)
    for j in range(4):
        for a in range(5):
            for key, value in c.multiply(sections[a], kappa[j]).items():
                linear[p.LI[key], 5*j+a] = value
    linear_basis, linear_certificate = kernel(linear)
    assert len(linear_basis) == 4
    centre_index = 0
    centre_matrix = sp.Matrix(4, 4, lambda i, j: linear_basis[j][5*i+centre_index])
    centre_determinant = field.to_sympy(field_matrix(centre_matrix).det())
    assert centre_determinant == certificate['centre_determinant']
    assert centre_determinant != 0
    input_indices = [1, 2, 3, 4]

    pairs = list(combinations_with_replacement(range(4), 2))
    ordinary = sp.zeros(54, 40)
    for i in range(4):
        for n, (a, b) in enumerate(pairs):
            product = c.multiply(c.multiply(sections[input_indices[a]],
                                            sections[input_indices[b]]), kappa[i])
            for key, value in product.items():
                ordinary[c.OUT_INDEX[key], 10*i+n] = value
    quadratic_basis, quadratic_certificate = kernel(ordinary)
    assert len(quadratic_basis) == 4 and quadratic_certificate['rank'] == 36

    x = sp.symbols('x0:4')
    N = sp.Matrix(4, 4, lambda i, j: sum(
        quadratic_basis[j][10*i+n]*x[a]*x[b]
        for n, (a, b) in enumerate(pairs)))
    symmetrizer = sp.Matrix([
        [(quadratic_basis[j][10*b+n] if i == a else 0)
         -(quadratic_basis[i][10*b+n] if j == a else 0)
         for a in range(4) for b in range(4)]
        for i, j in combinations(range(4), 2) for n in range(10)])
    symmetrizer_basis, symmetrizer_certificate = kernel(symmetrizer)
    assert symmetrizer.shape == (60, 16)
    assert not symmetrizer_basis and symmetrizer_certificate['rank'] == 16

    ring = field.poly_ring(*x)
    determinant = sp.Poly(ring.to_sympy(N.to_DM(extension=True).convert_to(ring).det()),
                         x, domain=field)
    assert determinant.total_degree() == 8 and len(determinant.terms()) == 119

    # All rational denominators are units at this split, unramified prime.
    prime, sqrt2_mod_prime = 1009, 439
    assert sp.isprime(prime) and sqrt2_mod_prime**2 % prime == 2
    slopes, intercepts = certificate['slopes'], certificate['intercepts']
    lines = [flint.nmod_poly([b, a], prime) for a, b in zip(slopes, intercepts)]
    specialized = flint.nmod_poly([0], prime)
    denominator_count = 0
    for powers, coefficient in determinant.terms():
        coefficient = field.to_sympy(field.from_sympy(coefficient))
        rational = sp.expand(coefficient).coeff(sqrt2, 0)
        irrational = sp.expand(coefficient).coeff(sqrt2, 1)
        assert sp.expand(rational+irrational*sqrt2-coefficient) == 0
        reduced = 0
        for value, multiplier in ((rational, 1), (irrational, sqrt2_mod_prime)):
            numerator, denominator = value.as_numer_denom()
            assert int(denominator) % prime != 0
            denominator_count += 1
            reduced = (reduced+int(numerator)*pow(int(denominator), -1, prime)*multiplier) % prime
        term = flint.nmod_poly([reduced], prime)
        for line, exponent in zip(lines, powers):
            term *= line**exponent
        specialized += term
    coefficients = [int(q) for q in specialized.coeffs()]
    assert coefficients == certificate['coefficients']
    assert specialized.degree() == determinant.total_degree() == 8
    variable = flint.nmod_poly([0, 1], prime)
    fourth = variable.pow_mod(prime**4, specialized)
    eighth = variable.pow_mod(prime**8, specialized)
    assert eighth == variable
    assert specialized.gcd(fourth-variable).degree() == 0
    # Thus every irreducible factor has degree dividing 8 but not 4;
    # degree 8 forces a single factor.  The preserved degree and Gauss
    # over the DVR at (1009, sqrt(2)-439) lift this to the number field.

    affine = [g[i].subs(V, 1) for i in input_indices]
    point = {t: 3, U: 2}
    assert field.from_sympy(affine[0].subs(point)) != field.zero
    ratios = [sp.cancel(affine[j]/affine[0], extension=sqrt2) for j in (1, 2)]
    jacobian_matrix = sp.Matrix([[sp.diff(q, v).subs(point) for v in (t, U)] for q in ratios])
    jacobian_value = field.to_sympy(field_matrix(jacobian_matrix).det())
    assert jacobian_value == (928-85*sqrt2)/1519 and jacobian_value != 0

    return {
        'kind': 'node', 'name': family+'_quadratic', 'coefficient_field': 'QQ(sqrt(2))',
        'off_diagonal': off_diagonal,
        'parameter': 'sqrt(2)/2', 'conjugate_parameter': '-sqrt(2)/2',
        'centre': [1, 0, 0, 0, 0], 'input_indices': input_indices,
        'linear_coefficient_shape': [24, 20],
        'linear_rank_certificate': linear_certificate,
        'centre_determinant': str(centre_determinant),
        'ordinary_quadratic_shape': [54, 40],
        'ordinary_quadratic_rank_certificate': quadratic_certificate,
        'quadratic_relation_identity': 'PASS over QQ(sqrt(2)), all 54 coefficients of four columns',
        'determinant_degree': 8, 'determinant_monomials': 119,
        'irreducibility_certificate': {
            'prime': prime, 'sqrt2_mod_prime': sqrt2_mod_prime,
            'rational_denominators_checked_nonzero': denominator_count,
            'line_slopes': slopes, 'line_intercepts': intercepts,
            'specialization_coefficients_ascending': coefficients,
            'fourth_Frobenius_remainder_ascending': [int(q) for q in fourth.coeffs()],
            'eighth_Frobenius_remainder_ascending': [int(q) for q in eighth.coeffs()],
            'fourth_Frobenius_gcd_degree': 0,
            'leading_coefficient': coefficients[-1],
        },
        'image_dimension_test': {'t': 3, 'U': 2, 'V': 1, 'Jacobian': str(jacobian_value)},
        'constant_symmetrizer_shape': [60, 16],
        'constant_symmetrizer_rank_certificate': symmetrizer_certificate,
        'constant_symmetrizer_dimension': 0,
        'conclusion': 'Both conjugate nodal '+family+' parameters admit no symmetric integral octic presentation at any admissible actual-window centre.',
    }


def analyze_quadratic_jordan_node():
    """Exclude G=[[lambda,1],[0,lambda]] at both roots of 2*lambda**2=1."""
    return _analyze_quadratic_node(1)


def analyze_quadratic_scalar_node():
    """Exclude G=lambda*I at both roots of 2*lambda**2=1."""
    return _analyze_quadratic_node(0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind', choices=('node', 'cusp', 'all'), default='all')
    parser.add_argument('--case', choices=('generic', 'jordan-quarter', 'jordan-quadratic', 'scalar-quadratic',
                                           'scalar-exceptions', 'all'), default='all')
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = []
    cases = []
    if args.case in ('generic', 'all'):
        cases.extend((kind, None, 'generic')
                     for kind in (('node', 'cusp') if args.kind == 'all' else (args.kind,)))
    if args.case in ('jordan-quarter', 'all') and args.kind in ('cusp', 'all'):
        cases.append(('cusp', [sp.Rational(1, 4), 1, 0, sp.Rational(1, 4)], 'jordan_quarter'))
    if args.case in ('scalar-exceptions', 'all'):
        for kind, value, name in [('node', sp.Rational(-1, 2), 'scalar_node_half'),
                                  ('cusp', sp.Rational(-5, 2), 'scalar_cusp_five_half'),
                                  ('cusp', sp.Rational(1, 4), 'scalar_cusp_quarter')]:
            if args.kind in (kind, 'all'):
                cases.append((kind, [value, 0, 0, value], name))
    quadratic_cases = []
    if args.kind in ('node', 'all'):
        if args.case in ('jordan-quadratic', 'all'):
            quadratic_cases.append(analyze_quadratic_jordan_node)
        if args.case in ('scalar-quadratic', 'all'):
            quadratic_cases.append(analyze_quadratic_scalar_node)
    assert cases or quadratic_cases, 'Jordan-quarter is cuspidal; the two quadratic-field cases are nodal.'
    for kind, gluing, name in cases:
        result = analyze(kind, gluing, name)
        results.append(result)
        print(json.dumps({key: result[key] for key in (
            'kind', 'name', 'centre', 'centre_determinant', 'ordinary_quadratic_shape',
            'determinant_degree', 'determinant_monomials', 'image_dimension_test',
            'constant_symmetrizer_shape', 'constant_symmetrizer_dimension')}, ensure_ascii=False), flush=True)
    for quadratic_case in quadratic_cases:
        result = quadratic_case()
        results.append(result)
        print(json.dumps({key: result[key] for key in (
            'kind', 'name', 'centre', 'centre_determinant', 'ordinary_quadratic_shape',
            'determinant_degree', 'determinant_monomials', 'image_dimension_test',
            'constant_symmetrizer_shape', 'constant_symmetrizer_dimension')}, ensure_ascii=False), flush=True)
    if args.json:
        args.json.write_text(json.dumps({
            'date': '2026-12-02', 'version': 2,
            'scope': 'Specified data and a proved centre-independent criterion; not a whole-family exclusion.',
            'results': results}, indent=2, ensure_ascii=False)+'\n')
    print('PASS: selected coefficient identities, image dimension, octic irreducibility and intrinsic symmetrizer obstructions.', flush=True)


if __name__ == '__main__':
    main()
