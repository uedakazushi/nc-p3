"""Smooth period-one witnesses in the two elliptic maximal-tangent families.

All inputs are reconstructed from the public Hesse relations at t=2.
An exact nonzero shift eigenclass gives a finite AS Ore window by the existing
geometric theorem.  The modular tangent calculation does not certify AS.
"""
import json
from itertools import product

import sympy as sp

from ternary_ore_parameters import presentation_pencil
from verify_external_relation_families import K, mat, null, top_equations
from verify_external_finite_window import linear_certificate

WORDS = list(product(range(4), repeat=4))
INDEX = {q: j for j, q in enumerate(WORDS)}


def witness(order):
    b = sp.Integer(1 if order == 2 else 2)
    u = sp.Integer(2) if order == 2 else sp.Rational(10, 3)
    mu = sp.Integer(1 if order == 2 else -1)
    discriminant = (1+b**3+u)**3-27*b**3*u
    assert discriminant == (10 if order == 2 else sp.Rational(31213, 27))
    eye = sp.eye(9)
    pure = sp.Matrix.hstack(*[
        (1, 1, u)[j]*eye[:, 4*j]
        + eye[:, 3*((j+1) % 3)+(j+2) % 3]
        + b*eye[:, 3*((j+2) % 3)+(j+1) % 3] for j in range(3)])
    left, right, q2, lift = presentation_pencil(pure)
    kernel = (left+mu*right).nullspace()
    assert len(kernel) == 6
    vector = sum(((j+1)*v for j, v in enumerate(kernel)), sp.zeros(18, 1))
    assert (left+mu*right)*vector == sp.zeros(30, 1)
    identity = sp.eye(3)
    translations = sp.Matrix.hstack(*[
        (q2*op).T.reshape(18, 1) for j in range(3) for op in
        (sp.kronecker_product(identity[:, j], identity),
         sp.kronecker_product(identity, identity[:, j]))])
    assert translations.rank() == 6
    assert translations.row_join(vector).rank() == 7
    correction = lift*sp.Matrix(3, 6, list(vector)).T
    relations = sp.zeros(16, 6)
    for j in range(3):
        for x, y in product(range(3), repeat=2):
            relations[4*x+y, j] = pure[3*x+y, j]
            relations[4*x+y, 3+j] = -correction[3*x+y, j]
        relations[12+j, 3+j] = 1
        relations[4*j+3, 3+j] = -mu
    equations = top_equations(null(mat(relations.T.tolist())).to_Matrix())
    highest = null(equations)
    assert equations.shape == (480, 256) and highest.shape == (256, 1)
    assert (equations*highest).is_zero_matrix
    tensor = [K.to_sympy(row[0]) for row in highest.to_list()]
    scale = next(v for v in tensor if v)
    tensor = [sp.cancel(v/scale) for v in tensor]
    assert all(v.is_Rational for v in tensor)
    assert all(tensor[INDEX[q[1:]+q[:1]]] == -mu*v for q, v in zip(WORDS, tensor))
    prime = 97
    residues = [int(v.p)*pow(int(v.q), -1, prime) % prime for v in tensor]
    ranks = linear_certificate({'prime': prime, 'tensor': residues})
    assert ranks['opposite_rank_lower_bound'] == (8 if order == 2 else 15)
    assert ranks['affine_tangent_dimension_upper_bound'] == (75 if order == 2 else 76)
    assert ranks['affine_orbit_dimension_lower_bound'] == 61
    return {'order': order, 'b': str(b), 'u': str(u), 'mu': int(mu),
            'smooth_discriminant': str(discriminant),
            'correction_rows': [[str(v) for v in row] for row in correction.tolist()],
            'translation_rank': 6, 'translation_plus_correction_rank': 7,
            'cyclic_scalar': int(-mu), **ranks}


if __name__ == '__main__':
    print(json.dumps({'field': 'Q', 'witnesses': [witness(2), witness(4)],
                      'limits': 'Existing all-degree AS, nonzero-class finiteness, '
                                'irreducible families and full boundary smoothing '
                                'are separate inputs. Order 4 uses the Hesse '
                                'degeneration, local quantum components and the finite dimension bound.'}, indent=2))
