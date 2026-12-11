"""Exact rational rank47 companion charts and their tangent maps.

A chart is returned only when the81-by48 operator has rank47 over QQ.
The normalized companion is reconstructed with one selected coordinate1.
The34-by48 differential is computed in the same fixed cokernel chart.
Neither a unit kernel nor its tangent rank alone certifies finite edges or AS.
The general local-ring argument is in four_cycle_quantum_component_germs.tex.
"""
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from check_finite_edge_completion_moment import INDEX, SL3, companion_operator, commutator, unit


def unpack(vector):
    return tuple(sum((vector[8*i+j]*SL3[j] for j in range(8)), sp.zeros(3))
                 for i in range(6))


def chart(F, Q):
    """Return a unit-pivot QQ chart and the exact Schur differential.

    The chosen minor and nonvanishing denominator must remain part of any
    symbolic extension of this chart. This evaluates one rational input.
    """
    if len(F) != 3 or len(Q) != 3:
        raise ValueError('Supply two triples of traceless3-by3 rational matrices.')
    for matrix in (*F, *Q):
        if matrix.shape != (3, 3) or sp.trace(matrix) != 0 or any(not x.is_Rational for x in matrix):
            raise ValueError('The coefficient field is QQ; matrices must be traceless3-by3.')
    matrix = companion_operator(F, Q)
    _, columns = matrix.to_DM().rref()
    if len(columns) != 47:
        raise ValueError(f'This chart requires rank47; actual rank is{len(columns)}.')
    _, rows = matrix[:, columns].T.to_DM().rref()
    free = next(i for i in range(48) if i not in columns)
    block = matrix.extract(rows, columns)
    block_inverse = block.inv()
    kernel = sp.zeros(48, 1)
    coefficient = -block_inverse * matrix.extract(rows, [free])
    for i, column in enumerate(columns):
        kernel[column] = coefficient[i]
    kernel[free] = 1
    assert matrix * kernel == sp.zeros(81, 1)
    completion = unpack(kernel)
    G, P = completion[:3], completion[3:]
    derivatives = []
    for side in range(2):
        for slot in range(3):
            for H in SL3:
                if side == 0:
                    column = [commutator(G[a], H)[b, d] if c == slot else 0
                              for a, b, c, d in INDEX]
                else:
                    column = [commutator(H, P[d])[a, c] if b == slot else 0
                              for a, b, c, d in INDEX]
                derivatives.append(sp.Matrix(column))
    derivative = sp.Matrix.hstack(*derivatives)
    other_rows = [i for i in range(81) if i not in rows]
    normal = (derivative[other_rows, :] - matrix.extract(other_rows, columns)
              * block_inverse * derivative[list(rows), :])
    normal_rank = normal.to_DM().rank()
    assert matrix.row_join(derivative).to_DM().rank() == 47 + normal_rank
    return {'pivot_rows': list(rows), 'pivot_columns': list(columns),
            'pivot_determinant': block.det(method='domain-ge'), 'free_column': free,
            'kernel': kernel, 'completion': (G, P), 'schur_differential': normal,
            'differential_rank': normal_rank, 'normalized_tangent_dimension': 48-normal_rank,
            'finite_or_as_certified': False}


def rotation(data):
    G, F, Q, P = data
    return tuple(x.T for x in Q), tuple(x.T for x in P), F, G


def check_completion(data, expected_rank):
    G, F, Q, P = data
    result = chart(F, Q)
    gg, pp = result['completion']
    first = next((i, a, b) for i, x in enumerate((*G, *P))
                 for a in range(3) for b in range(3) if x[a, b])
    i, a, b = first
    scale = (*gg, *pp)[i][a, b] / (*G, *P)[i][a, b]
    assert scale != 0
    assert all(x == scale*y for x, y in zip((*gg, *pp), (*G, *P)))
    assert result['differential_rank'] == expected_rank
    return {'kernel_dimension': 1, 'schur_shape': [34, 48],
            'differential_rank': expected_rank,
            'pivot_determinant': str(result['pivot_determinant'])}


def main():
    # Exact integer versions of the saved split mixed input; no p-adic lift.
    # D_i has ones in the two off-diagonal positions complementary to i.
    J = (unit(1, 2)-unit(2, 1), unit(2, 0)-unit(0, 2), unit(0, 1)-unit(1, 0))
    D = tuple(x.applyfunc(abs) for x in J)
    data = (D, tuple(-x for x in D), J, J)
    reports = []
    for _ in range(4):
        reports.append(check_completion(data, 15))
        data = rotation(data)
    negative = check_completion((J, J, J, tuple(-x for x in J)), 18)
    # The independent older fixture has kernel dimension2 and must not be
    # silently normalized using a rank47 pivot.
    from check_marked_completion_frobenius import quartic_obstruction_sample
    _, F, Q, _ = quartic_obstruction_sample()
    try:
        chart(F, Q)
    except ValueError as error:
        assert 'actual rank is46' in str(error)
    else:
        raise AssertionError('A kernel2 input was accepted by the rank47 chart.')
    import json
    print(json.dumps({'field': 'QQ', 'status': 'PASS', 'saved_mixed_four_rotations': reports,
                      'nonfinite_skew_control': negative, 'kernel2_rejected': True,
                      'scope': 'Exact linear ranks and reconstructed companions only; '
                               'finite-edge and AS certificates are retained inputs, not rerun.'}, indent=2))


if __name__ == '__main__':
    main()
