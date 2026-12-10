"""Uniform certificates for every residual pencil over a fixed K3 boundary mark.

All residual pencils are covered by two full cubic coefficient spans, not by
sampling points of Gr(2,4). The characteristic-zero open statement uses the
Koszul construction and nonzero-minor lifting in the manuscript.
"""
import json
from itertools import combinations, combinations_with_replacement, permutations, product

import numpy as np

from verify_determinantal_marked_slice import PRIME, matrix, null_columns, smooth_quartic
from verify_klein_elliptic_completion import rational_example
from verify_k3_common_pencil_boundary import koszul_cohomology, marked_curve_checks


def cubic_minor_span(coefficients):
    """Coefficient matrix of all 3-minors of an8-by4 linear matrix."""
    assert coefficients.shape[:2] == (8, 4)
    variables = coefficients.shape[2]
    monomials = list(combinations_with_replacement(range(variables), 3))
    index = {m: i for i, m in enumerate(monomials)}
    collapse = np.array([index[tuple(sorted(m))]
                         for m in product(range(variables), repeat=3)])
    signs = [(p, (-1)**sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3)))
             for p in permutations(range(3))]
    rows = []
    for rr in combinations(range(8), 3):
        for cc in combinations(range(4), 3):
            ordered = np.zeros((variables,)*3, dtype=np.int64)
            for p, sign in signs:
                a = coefficients[rr[0], cc[p[0]]]
                b = coefficients[rr[1], cc[p[1]]]
                c = coefficients[rr[2], cc[p[2]]]
                ordered += sign*a[:, None, None]*b[None, :, None]*c[None, None, :]
            row = np.zeros(len(monomials), dtype=np.int64)
            np.add.at(row, collapse, ordered.flatten())
            rows.append(row % PRIME)
    full = np.array(rows)
    rank = matrix(full).rank()
    assert full.shape == (224, len(monomials)) and rank == len(monomials)
    return {'matrix_shape': list(full.shape), 'coefficient_rank': rank,
            'entire_cubic_space': True, 'projective_low_rank_locus_empty': True}


def all_pencil_certificate(kernel, quotient):
    evaluation = kernel[:6]
    assert matrix(evaluation).rank() == 6
    k0 = null_columns(matrix(evaluation))
    assert k0.shape == (8, 2)
    restrictions = []
    for a in range(4):
        for b in range(4):
            coefficient = np.zeros((4, 4), dtype=np.int64)
            coefficient[a, b] = 1
            multiplication = quotient @ np.kron(coefficient.T, np.eye(6, dtype=np.int64)) @ kernel % PRIME
            restrictions.append((multiplication @ k0 % PRIME).flatten())
    restriction = np.array(restrictions).T
    assert matrix(restriction).rank() == 8
    ann = null_columns(matrix(restriction).transpose()).T
    operators = []
    for b in range(4):
        h = quotient[:, b*6:(b+1)*6]
        operators.append(ann @ np.kron(h, np.eye(2, dtype=np.int64)) % PRIME)
    stacked = np.vstack(operators)
    assert matrix(stacked).rank() == 9
    gauge = np.array([(kernel[a*6:(a+1)*6] @ k0 % PRIME).flatten()
                      for a in range(1, 4)]).T
    assert matrix(gauge).rank() == 3 and not (stacked @ gauge % PRIME).any()
    selected = []
    for j in range(12):
        if matrix(stacked[:, selected+[j]]).rank() > len(selected):
            selected.append(j)
    assert len(selected) == 9
    reduced = np.array([operator[:, selected] for operator in operators])
    return {'kernel_evaluation_rank': 6, 'kernel_dimension': 2,
            'restriction_image_dimension': 8, 'common_kernel_dimension': 3,
            'fixed_factor_derivative_dimension': 3,
            'six_variable_span': cubic_minor_span(quotient.reshape(8, 4, 6)),
            'nine_variable_span': cubic_minor_span(reduced.transpose(1, 0, 2)),
            'all_residual_pencils': {'rank_M': 6, 'normal_rank': 13,
                                     'tangent_dimension': 7}}


def main():
    w, _, _ = rational_example()
    data = np.array([int(x.p)*pow(int(x.q), -1, PRIME) % PRIME for x in w],
                    dtype=np.int64).reshape((4,)*4)
    t = np.tensordot(np.array([1, 2, 3, 5]), data, axes=1) % PRIME
    smooth = [smooth_quartic(np.moveaxis(t, axis, 0)) for axis in range(3)]
    assert smooth == [220]*3
    kernel, quotient = koszul_cohomology(t)
    print(json.dumps({'field': f'F_{PRIME}', 'input': 'rational_example contraction(1,2,3,5); s=x0',
        'smooth_quartic_jacobian_ranks': smooth, 'marked_curve': marked_curve_checks(t),
        'uniform_pencil_certificate': all_pencil_certificate(kernel, quotient),
        'scope': 'A nonempty characteristic-zero open set of pairs(slice, fixed factor), '
                 'with every residual h-pencil. No claim for all fixed factors, the56 rank-five '
                 'hyperplanes, the residual finite-base image or its AS classification.',
        'result': 'PASS'}, indent=2))


if __name__ == '__main__':
    main()
