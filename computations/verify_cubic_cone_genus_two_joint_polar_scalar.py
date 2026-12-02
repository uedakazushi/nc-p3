#!/usr/bin/env python3
"""Scalar joint-gluing polar obstruction over QQ(lambda).

2026-12-02 / v1.  Exact polynomial identities plus a full rational fibre
at lambda=2 prove exclusion on a nonempty dense minor-open of each scalar
line, with the other six geometric parameters fixed as stated in the paper.
This does NOT assert exclusion of every scalar value or every scalar stratum.

The 47 KB input stores four polynomial linear syzygies and eight residual
quadratic relations.  It stores neither large elimination output nor scratch
files.  All identities, kernel dimensions and the minor-open are regenerated.
Python 3 and SymPy are required; python-flint accelerates SymPy's QQ algebra.
"""
from __future__ import annotations

import argparse
import json
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_coefficients as c
from verify_cubic_cone_genus_two_joint_polar_special import operators, hessian

LAM = sp.Symbol('lambda')
YP = list(combinations_with_replacement(range(5), 2))
DATA = Path(__file__).with_name('cubic_cone_genus_two_joint_polar_scalar_data.json')


def polynomial_primitive(values):
    """Clear rational-function denominators and remove polynomial content."""
    values = [sp.cancel(q) for q in values]
    denominator = sp.lcm([sp.denom(q) for q in values])
    values = [sp.expand(q*denominator) for q in values]
    content = sp.gcd(values)
    return [sp.cancel(q/content) for q in values] if content else values


def decode(rows, width):
    answer = []
    for sparse in rows:
        row = [sp.S.Zero]*width
        for column, coefficients in sparse:
            row[column] = sum(sp.Rational(q)*LAM**j for j, q in enumerate(coefficients))
        answer.append(row)
    return answer


def input_chart(kind):
    """A polynomial frame with no parameter-dependent change of input basis."""
    t, U, V = c.t, c.U, c.V
    if kind == 'node':
        z = sp.symbols('b0 b1 b2 d0 d2')
        b0, b1, b2, d0, d2 = z
        value = (sp.Rational(1, 2)-3*LAM)*d0-d2
        at_two = (1+8*LAM)*b0+2*b1+4*b2
        b = b0+b1*t+b2*t**2+LAM*b0*t**3
        d = d0-((sp.Rational(1, 2)+4*LAM)*d0+2*d2)*t+d2*t**2+LAM*d0*t**3
        exponent = 1
    else:
        z = sp.symbols('b0 b2 b3 d0 d3')
        b0, b2, b3, d0, d3 = z
        value = (3+2*LAM)*d0/4-d3
        at_two = (1+2*LAM)*b0+4*b2+8*b3
        b = b0+LAM*b0*t+b2*t**2+b3*t**3
        d = d0+LAM*d0*t-((1+2*LAM)*d0/4+2*d3)*t**2+d3*t**3
        exponent = 2
    a = 2*value+at_two-(value+at_two)*t
    f = a*U**2+b*U*V+t**exponent*d*V**2
    assert sp.expand(f.subs({t: 2, U: 0, V: 1})) == 0
    assert sp.expand(f.subs({t: 2, U: 1, V: 1})) == 0
    assert sp.expand(d.subs(t, 1)-a.subs(t, 1)) == 0
    g = [sp.expand(sp.diff(f, q)) for q in z]
    W = sp.Matrix([[sp.Poly(q, t, U, V).coeff_monomial(t**k*U**(2-j)*V**j)
                    for j, k in c.INPUT_KEYS] for q in g])
    sections = [{key: q for key, q in zip(c.INPUT_KEYS, W.row(i)) if q}
                for i in range(5)]
    kappa = [{(0, 0): -1, (0, 1): 1},
             ({(1, 0): 1, (1, 3): 1} if kind == 'node' else {(1, 0): 1}),
             {(1, 1 if kind == 'node' else 2): 1},
             {(1, 2 if kind == 'node' else 3): 1}]
    E = sp.Matrix([[sp.Poly(q, t, U, V).coeff_monomial(x) for q in g]
                   for x in (U**2, t*U**2)])
    return g, W, sections, kappa, E


def symmetric_product(v, w, same):
    out = []
    for i, j in c.PAIRS:
        for a, b in YP:
            q = v[5*i+a]*w[5*j+b]
            if a != b:
                q += v[5*i+b]*w[5*j+a]
            if not same:
                q += w[5*i+a]*v[5*j+b]
                if a != b:
                    q += w[5*i+b]*v[5*j+a]
            out.append(sp.expand(q))
    return polynomial_primitive(out)


def zero_product(left, right):
    a, b = left.to_DM(), right.to_DM()
    a, b = a.unify(b)
    assert (a*b).is_zero_matrix


def exact_polynomial_kernel(matrix):
    raw = matrix.to_DM().nullspace().to_Matrix()
    answer = sp.Matrix([polynomial_primitive(raw.row(i)) for i in range(raw.rows)])
    zero_product(matrix, answer.T)
    return answer


def minor_certificate(matrix, name, expected_rank, point=2):
    """Record a specified nonzero polynomial minor by its indices and value.

    For a polynomial matrix M(lambda), these indices define the literal
    polynomial det(M[I,J]); its nonzero residue at lambda=2 proves it is
    nonzero over QQ.  No finite-field upper rank bound is used.
    """
    fixed = matrix.subs(LAM, point)
    rows, columns = c.modular_pivots(fixed)
    assert len(rows) == expected_rank, (name, len(rows), expected_rank)
    value = c.determinant_mod(fixed.extract(rows, columns))
    assert value
    return dict(matrix=name, shape=list(matrix.shape), rank=expected_rank,
                rows=rows, columns=columns, specialization=point,
                prime=c.PRIME, determinant_mod_prime=value)


def minors_matrix(tensors):
    """All 2x2 minors as rows of coefficients in Sym^2(kernel coordinates)."""
    d = len(tensors)
    pairs = list(combinations_with_replacement(range(d), 2))
    rows = []
    for i, j in combinations(range(tensors[0].rows), 2):
        for a, b in combinations(range(tensors[0].cols), 2):
            row = []
            for v, w in pairs:
                q = tensors[v][i, a]*tensors[w][j, b]-tensors[v][i, b]*tensors[w][j, a]
                if v != w:
                    q += tensors[w][i, a]*tensors[v][j, b]-tensors[w][i, b]*tensors[v][j, a]
                row.append(sp.expand(q))
            # Preserve the canonical row labels even when a row vanishes at
            # the base point: specialization must not shift minor indices.
            rows.append(row)
    return sp.Matrix(rows) if rows else sp.zeros(0, len(pairs))


def rational_kernel(matrix):
    raw = matrix.to_DM().convert_to(sp.QQ).to_dense().nullspace().to_Matrix()
    answer = sp.Matrix([c.primitive(raw.row(i)) for i in range(raw.rows)])
    zero_product(matrix, answer.T)
    return answer


def analyze(kind, datum):
    def report(stage):
        print(f'{kind}: {stage}', flush=True)
    g, W, sections, kappa, E = input_chart(kind)
    B, A = operators(sections, kappa)
    v = decode(datum['linear_basis'], 20)
    residual = decode(datum['residual_basis'], 150)
    products = [symmetric_product(v[i], v[j], i == j)
                for i, j in combinations_with_replacement(range(4), 2)]
    basis = products+residual
    V, Q = sp.Matrix(v), sp.Matrix(basis)
    assert V.shape == (4, 20) and Q.shape == (18, 150)
    zero_product(B, V.T)
    zero_product(A, Q.T)
    certificates = [minor_certificate(W, 'input_frame', 5),
                    minor_certificate(E, 'negative_section', 2),
                    minor_certificate(B, 'linear_operator', 16),
                    minor_certificate(V, 'linear_kernel_frame', 4),
                    minor_certificate(sp.Matrix(products), 'symmetric_product_frame', 10),
                    minor_certificate(A, 'quadratic_operator', 132),
                    minor_certificate(Q, 'quadratic_kernel_frame', 18)]
    report('all polynomial linear/quadratic identities and full rank sandwiches verified')

    # The full derivative image of the ten products is contained in this
    # sixteen-column map C |-> C L^t + L C^t; no equality is needed.
    D = sp.zeros(50, 16)
    for i, (a, b) in enumerate(c.PAIRS):
        for j in range(5):
            for u in range(4):
                for w in range(4):
                    D[5*i+j, 4*u+w] = ((v[w][5*b+j] if a == u else 0)
                                       +(v[w][5*a+j] if b == u else 0))
    T = exact_polynomial_kernel(D.T)
    assert T.shape == (34, 50)
    P = sp.Matrix.hstack(*(hessian(q) for q in products))
    zero_product(T, P)
    R = sp.Matrix.hstack(*(hessian(q) for q in residual))
    Z = (T*R).applyfunc(sp.expand)
    K = exact_polynomial_kernel(Z)
    kernel_dimension = 10 if kind == 'node' else 11
    assert K.shape == (kernel_dimension, 40)
    certificates += [minor_certificate(D, 'constant_matrix_derivative', 16),
                     minor_certificate(T, 'left_annihilator_frame', 34),
                     minor_certificate(Z, 'residual_polar', 40-kernel_dimension)]
    # A polynomial kernel frame need only be independent over QQ(lambda).
    # lambda=3 is allowed for this upper-bound check; the open is based at2.
    for point in (2, 3, 5, 7, 11):
        if len(c.modular_pivots(K.subs(LAM, point))[0]) == kernel_dimension:
            certificates.append(minor_certificate(K, 'generic_polar_kernel_frame', kernel_dimension, point))
            break
    else:
        raise ArithmeticError('Could not certify generic kernel independence')
    report(f'generic polar kernel dimension {kernel_dimension} verified')

    ZE = (Z*sp.kronecker_product(sp.eye(8), E.T)).applyfunc(sp.expand)
    J = exact_polynomial_kernel(ZE)
    assert J.shape == (4, 16)
    MJ = minors_matrix([sp.Matrix(8, 2, list(J.row(i))) for i in range(4)])
    QJ = exact_polynomial_kernel(MJ)
    assert QJ.shape == (6, 10)
    certificates += [minor_certificate(ZE, 'E_supported_operator', 12),
                     minor_certificate(J, 'E_supported_kernel_frame', 4),
                     minor_certificate(MJ, 'restricted_quadratic_minors', 4),
                     minor_certificate(QJ, 'restricted_quadratic_dual_frame', 6)]
    report('E-supported kernel dimension4 and restricted minor rank4 verified')

    # Independent exact specialization avoids assuming an arbitrary symbolic
    # elimination frame is a frame at2.  These minors are the lower bound in
    # the support-stability lemma, not a claim about every specialization.
    Z2 = Z.subs(LAM, 2)
    K2 = rational_kernel(Z2)
    assert K2.shape == (kernel_dimension, 40)
    M2 = minors_matrix([sp.Matrix(8, 5, list(K2.row(i))) for i in range(K2.rows)])
    total_rank = 49 if kind == 'node' else 60
    total_certificate = minor_certificate(M2, 'full_quadratic_minors_at_2', total_rank)
    certificates.append(total_certificate)
    # To turn this into the exact defining minor on the base, use the local
    # kernel projection I-iota_J Z_IJ^{-1}Z_I from the specified residual-polar
    # pivot.  Apply it to the constant columns K2^t, then take the indicated
    # 2x2-minor coefficient minor.  At2 this is exactly K2 and M2 above.
    report(f'full quadratic minor rank {total_rank} at2; six dual relations force E-support')
    return dict(kind=kind, parameter='lambda', base_point=2,
                quadratic_kernel_dimension=18, linear_kernel_dimension=4,
                derivative_image_dimension=16, polar_kernel_dimension=kernel_dimension,
                E_supported_dimension=4, restricted_minor_rank=4,
                full_minor_rank_at_base=total_rank, quadratic_dual_dimension=6,
                scope='nonempty dense minor-open of this fixed-data scalar line, not all scalar values',
                defining_open=dict(
                    polynomial_factors='determinants of recorded polynomial-matrix minors with specialization2; plus the cleared full-minor determinant of the local projected kernel frame',
                    full_kernel_frame_at_base=K2.tolist(),
                    local_frame='Pi(lambda)=I40-iota_J*(Z[I,J])^{-1}*Z[I,:]; columns Pi(lambda)*K2^t',
                    denominator_clearing='Multiply local frame by delta=det(Z[I,J]); its quadratic-minor coefficient matrix is polynomial. Use the full_quadratic_minors_at_2 index sets on this matrix.',
                    note='The generic_polar_kernel_frame minor at another point is only an independence certificate and is not a factor of the base-point2 open.'),
                minor_certificates=certificates)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind', choices=('node', 'cusp', 'all'), default='all')
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    data = json.loads(DATA.read_text())['data']
    results = []
    for kind in (('node', 'cusp') if args.kind == 'all' else (args.kind,)):
        results.append(analyze(kind, data[kind]))
    result = dict(version=1, date='2026-12-02', field='QQ(lambda)', results=results)
    if args.json:
        args.json.write_text(json.dumps(result, indent=2, default=str)+'\n')
    print('PASS: scalar-line nonempty-open support exclusion; exceptional values retained', flush=True)


if __name__ == '__main__':
    main()
