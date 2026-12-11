"""Exact homogeneous minor certificates for the contact-pencil filter.

The algebraic input is a linear matrix pencil s*A+t*B and a selected minor.
No finite-edge, contact-kernel-dimension, or AS hypothesis is certified here.
GF(1009) output requires a separate exact kernel and good-reduction argument
before it can be used in characteristic zero. All projective roots, including
infinity, are included. The default checks use synthetic matrix pencils;
--edge also rechecks one previously certified geometric edge, with b=1.
"""
import argparse
import json

import numpy as np
import sympy as sp

from verify_finite_edge_contact_quartics import PRIME, reduce_mod
from verify_octic_double_defect_link_quartic import determinant_mod
from verify_single_edge_contact_tangent import (
    common_contact_differential_system, quotient_obstruction_system,
)


def residue(value):
    value = sp.Rational(value)
    return int(value.p) * pow(int(value.q), -1, PRIME) % PRIME


def minor_certificate(a, b, rows, columns, field='QQ'):
    """Certify a nonzero homogeneous d-minor, d>=16, over QQ or GF(1009).

    Interpolation is exact because a determinant of a linear d-by-d pencil
    has degree at most d. The extra evaluation and infinity coefficient are
    independent consistency checks, not substitutes for that degree bound.
    """
    if field not in ('QQ', f'GF({PRIME})'):
        raise ValueError('Supported fields: QQ and GF(1009).')
    d = len(rows)
    if d < 16 or len(columns) != d or len(set(rows)) != d or len(set(columns)) != d:
        raise ValueError('Select distinct rows and columns of a square minor of size >=16.')
    if d + 2 >= PRIME and field != 'QQ':
        raise ValueError('Interpolation knots must be distinct in the coefficient field.')
    aa = sp.Matrix(a).extract(rows, columns)
    bb = sp.Matrix(b).extract(rows, columns)
    modular = field != 'QQ'
    if modular:
        am = np.array(aa.applyfunc(residue).tolist(), dtype=np.int64)
        bm = np.array(bb.applyfunc(residue).tolist(), dtype=np.int64)

        def determinant(value):
            return determinant_mod((am + value * bm) % PRIME)

        infinity_value = determinant_mod(bm)
    else:
        if any(not x.is_Rational for x in list(aa) + list(bb)):
            raise ValueError('The QQ certificate requires rational entries.')

        def determinant(value):
            return (aa + value * bb).det(method='domain-ge')

        infinity_value = bb.det(method='domain-ge')
    vandermonde = sp.Matrix([[sp.Integer(i)**j for j in range(d + 1)]
                             for i in range(d + 1)])
    coefficients = list(vandermonde.inv() * sp.Matrix([determinant(i) for i in range(d + 1)]))
    if modular:
        coefficients = list(map(residue, coefficients))
    t = sp.Symbol('t')
    expression = sum(c * t**i for i, c in enumerate(coefficients))
    poly = sp.Poly(expression, t, modulus=PRIME) if modular else sp.Poly(expression, t, domain=sp.QQ)
    if poly.is_zero:
        raise ValueError('The selected minor is identically zero; choose another minor.')
    extra = poly.eval(d + 2) - determinant(d + 2)
    assert (residue(extra) == 0) if modular else (extra == 0)
    leading_difference = coefficients[d] - infinity_value
    assert (residue(leading_difference) == 0) if modular else (leading_difference == 0)
    threshold = d - 15
    infinity_order = d - poly.degree()
    factors = poly.factor_list()[1]
    eligible = [(f, multiplicity) for f, multiplicity in factors if multiplicity >= threshold]
    candidate_count = sum(f.degree() for f, _ in eligible) + int(infinity_order >= threshold)
    assert candidate_count <= d // threshold
    scalar = (lambda x: int(x) % PRIME) if modular else (lambda x: str(x))
    return {
        'field': field, 'minor_size': d,
        'homogeneous_coefficients_s_to_t': [scalar(c) for c in coefficients],
        'required_root_order': threshold,
        'infinity_order': infinity_order,
        'eligible_affine_factors': [
            {'coefficients_high_to_low': [scalar(c) for c in f.all_coeffs()],
             'multiplicity': multiplicity, 'geometric_root_count': f.degree()}
            for f, multiplicity in eligible
        ],
        'eligible_geometric_projective_roots': candidate_count,
        'homogeneous_squarefree': all(m == 1 for _, m in factors) and infinity_order <= 1,
        'universal_candidate_bound': d // threshold,
        'geometric_hypotheses_certified': False,
        'characteristic_zero_transfer': 'not_attempted' if modular else 'exact_rational_pencil_only',
    }


def witness_minor(a, b, value=0, size=17):
    """Choose a witnessed minor over GF(1009); do not claim generic rank."""
    value = int(value) % PRIME
    evaluated = ((np.asarray(a, dtype=np.int64) % PRIME)
                 + value * (np.asarray(b, dtype=np.int64) % PRIME)) % PRIME
    columns = reduce_mod(evaluated)[1]
    if len(columns) < size:
        raise ValueError('This value does not witness the requested minor size.')
    columns = columns[:size]
    rows = reduce_mod(evaluated[:, columns].T)[1]
    assert len(rows) == size
    return rows, columns


def check_cokernel_charts():
    rng = np.random.default_rng(1917)
    contact = rng.integers(0, PRIME, size=(8, 4)) @ rng.integers(0, PRIME, size=(4, 6)) % PRIME
    assert len(reduce_mod(contact)[1]) == 4  # Six columns, two-dimensional kernel.
    a, b = [rng.integers(0, PRIME, size=(8, 7)) for _ in range(2)]
    na, nb, nab = quotient_obstruction_system(contact, [a, b, (2*a + 3*b) % PRIME])
    assert np.array_equal(nab, (2*na + 3*nb) % PRIME)
    for derivative, normal in [(a, na), (b, nb), (2*a + 3*b, nab)]:
        assert len(reduce_mod(normal)[1]) == len(reduce_mod(np.column_stack((contact, derivative)))[1]) - 4
    perturbation = contact @ rng.integers(0, PRIME, size=(6, 7)) % PRIME
    (same,) = quotient_obstruction_system(contact, [(a + perturbation) % PRIME])
    assert np.array_equal(same, na)
    (zero_image,) = quotient_obstruction_system(np.zeros((8, 6), dtype=np.int64), [a])
    assert np.array_equal(zero_image, a)
    (full_image,) = quotient_obstruction_system(np.eye(8, dtype=np.int64), [a])
    assert not np.any(full_image)


def check_pencils():
    indices = list(range(17))
    squarefree_a, squarefree_b = -sp.diag(*range(17)), sp.eye(17)
    repeated_a = sp.diag(0, 0, *([1] * 15))
    repeated_b = sp.diag(1, 1, *([0] * 15))
    simple_infinity_a = sp.diag(1, *[-i for i in range(16)])
    simple_infinity_b = sp.diag(0, *([1] * 16))
    reports = {}
    for field in ('QQ', f'GF({PRIME})'):
        sixteen_a = sp.diag(1, *[-i for i in range(15)])
        sixteen_b = sp.diag(0, *([1]*15))
        sixteen = minor_certificate(sixteen_a, sixteen_b, list(range(16)), list(range(16)), field)
        assert sixteen['required_root_order'] == 1 and sixteen['infinity_order'] == 1
        assert sixteen['eligible_geometric_projective_roots'] == 16
        clean = minor_certificate(squarefree_a, squarefree_b, indices, indices, field)
        repeated = minor_certificate(repeated_a, repeated_b, indices, indices, field)
        infinite = minor_certificate(simple_infinity_a, simple_infinity_b, indices, indices, field)
        assert clean['homogeneous_squarefree'] and clean['eligible_geometric_projective_roots'] == 0
        assert repeated['infinity_order'] == 15 and repeated['eligible_geometric_projective_roots'] == 2
        assert not repeated['homogeneous_squarefree']
        assert infinite['infinity_order'] == 1 and infinite['homogeneous_squarefree']
        assert infinite['eligible_geometric_projective_roots'] == 0
        reports[field] = {'size16_including_infinity_candidates': 16,
                          'squarefree_candidate_count': 0,
                          'repeated_finite_and_infinite_candidates': 2,
                          'simple_infinity_candidate_count': 0}
    rows, columns = witness_minor(np.array(squarefree_a.tolist(), dtype=np.int64),
                                  np.eye(17, dtype=np.int64), value=18)
    assert rows == columns == indices
    return reports


def check_known_edge():
    from verify_klein_elliptic_completion import rational_example
    w, _, _ = rational_example()
    basis = np.array([[residue(c) for c in col] for col in w.columnspace()],
                     dtype=np.int64).reshape(6, 4, 4)
    system = common_contact_differential_system(basis)
    assert system['contact_rank'] == 125
    assert system['quartics'].shape == (126, 1)
    assert [len(reduce_mod(m)[1]) for m in system['normal_maps']] == [15]
    assert system['gauge_rank'] == 66
    return {'field': f'GF({PRIME})', 'contact_kernel_dimension': 1,
            'common_derivative_rank': 15, 'gauge_rank': 66,
            'scope': 'One existing edge linear-algebra regression only; no new AS certificate.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--edge', action='store_true', help='Also recheck one existing b=1 geometric edge.')
    args = parser.parse_args()
    check_cokernel_charts()
    report = {'status': 'PASS', 'synthetic_minor_checks': check_pencils(),
              'cokernel_charts': 'PASS: nullity2, linearity, image perturbations, rank0 and full rank',
              'new_geometric_pencil_classified': False}
    if args.edge:
        report['known_edge'] = check_known_edge()
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
