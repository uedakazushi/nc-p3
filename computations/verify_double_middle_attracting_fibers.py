"""Constant-rank certificates for both full attracting families, including a=-1.

The nonlinear lifting conclusion uses the positive-weight elimination lemma
and generic ambient smoothness, not a truncated obstruction calculation.
"""
import json
from itertools import product

import sympy as sp

from verify_finite_torus_slices import double_middle
from verify_finite_torus_all_tangents import (
    PAIRS, WORDS, rank_chart, schur_blocks, unit_part_removed,
)


def verify():
    a = sp.Symbol('a')
    weights = (0, 1, 1, 2)
    indices = [1, 2, 3, 5, 7, 11]
    tensor = double_middle(a)
    assert all(sum(weights[j] for j in q) == 4 for q, v in tensor.items() if v)
    # Every term of either pivot determinant has relative weight zero.
    # All positive (or all negative) perturbations therefore leave it unchanged.
    pair_weights = [sum(weights[j] for j in p) for p in PAIRS]
    assert 2*sum(pair_weights[j] for j in indices) == 6*4
    blocks, determinants = schur_blocks(tensor, weights, (a,), (a, a-1),
                                        indices, indices)
    certificates = []
    for degree in [0, 1, 2, 3, 5, 6, 7, 8]:
        matrix = blocks[degree]
        rows, cols = rank_chart(matrix)
        minor = sp.factor(matrix.extract(rows, cols).det(method='domain-ge'))
        assert unit_part_removed(minor, (a,), (a, a-1)) == 1
        kernel = matrix.cols-len(cols)
        assert kernel == {0: 0, 1: 2, 2: 7, 3: 18, 5: 18, 6: 7, 7: 2, 8: 0}[degree]
        certificates.append({'word_weight': degree, 'kernel': kernel,
                             'rows': rows, 'columns': cols, 'unit_minor': str(minor)})
    special = {q: v.subs(a, -1) if hasattr(v, 'subs') else v
               for q, v in tensor.items()}
    orbit_ranks = []
    for shift in range(-2, 3):
        words = [q for q in WORDS if sum(weights[j] for j in q) == 4+shift]
        generators = [(i, x, y) for i, x, y in product(range(4), repeat=3)
                      if weights[x]-weights[y] == shift]
        matrix = sp.Matrix([
            [special.get(q[:i]+(y,)+q[i+1:], 0) if q[i] == x else 0 for q in words]
            for i, x, y in generators])
        orbit_ranks.append(matrix.rank())
    assert orbit_ranks == [4, 16, 20, 16, 4]
    assert sum(orbit_ranks) == 60  # projective orbit dimension59; stabilizer1.
    assert sum(c['kernel'] for c in certificates if c['word_weight'] > 4) == 27
    return {'coefficient_ring': 'Q[a,1/(a*(a-1))]',
            'pivot_determinants': determinants, 'nonzero_weight_blocks': certificates,
            'special_affine_orbit_by_weight': orbit_ranks,
            'special_projective_stabilizer_dimension': 1,
            'each_attracting_family_relative_dimension': 27,
            'proof_inputs': 'Generic ambient smoothness and all-degree AS are separate '
                            'inputs. Exact positive-weight elimination supplies all '
                            'higher orders and all parameters, including a=-1.'}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
