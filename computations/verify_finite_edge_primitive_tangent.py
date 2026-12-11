"""Differentiate a genuine finite point-pair algebra from six QQ relations.

The unit chart and rank-three projection check certify a finite edge, not an
AS window. Supplied relation directions need separate window constraints.
"""
import json
from itertools import combinations

import sympy as sp

from verify_finite_edge_trace_square import edge_algebra
from verify_no_simple_normal_differential import characteristic_derivative


def primitive_tangent_data(relations, linear_form, primitive, directions):
    """Return P and its coefficient derivative B for exact relation directions.

The chart is x/ell and the primitive element is sum primitive[j]*x_j/ell.
P and all columns of B use the same ascending coefficient convention as
normal_on_allowed_tangents. A nonprimitive element is rejected.
"""
    primitive = sp.Matrix(primitive)
    if primitive.shape != (4, 1) or any(not c.is_Rational for c in primitive):
        raise ValueError('Use four exact QQ primitive-element coefficients.')
    directions = [sp.Matrix(direction) for direction in directions]
    if any(a.shape != (6, 16) or any(not c.is_Rational for c in a) for a in directions):
        raise ValueError('Use exact QQ six-by-sixteen relation directions.')
    chart = edge_algebra(relations, linear_form, return_chart=True)
    coord = chart['coordinate_matrices']
    multiplier = sum((primitive[j]*coord[j] for j in range(4)), sp.zeros(20))
    unit = sp.eye(20)[:, 0]
    powers = [unit]
    for _ in range(19):
        powers.append(multiplier*powers[-1])
    if sp.Matrix.hstack(*powers).to_DM().rank() != 20:
        raise ValueError('The selected point-algebra element is not primitive.')
    t = sp.Symbol('t')
    polynomial = multiplier.charpoly(t).as_poly().set_domain(sp.QQ)
    x = chart['variables']
    derivatives, coordinate_derivatives = [], []
    coefficient_columns = []
    for direction in directions:
        dl = sp.Matrix(6, 4, lambda i, j: sum(direction[i, 4*a+j]*x[a] for a in range(4)))
        dmaximal = []
        for rows in combinations(range(6), 4):
            value = 0
            for i, row in enumerate(rows):
                for col in range(4):
                    other_rows = tuple(r for r in rows if r != row)
                    other_cols = tuple(c for c in range(4) if c != col)
                    value += (-1)**(i+col)*dl[row, col]*chart['cubic_minors'][other_rows, other_cols]
            p = sp.Poly(value, *x, domain=sp.QQ)
            dmaximal.append(sp.Matrix([p.coeff_monomial(e) for e in chart['quartic_exponents']]))
        dblock = sp.Matrix.hstack(*dmaximal, sp.zeros(35, 20))
        dreduction = -chart['reduction']*dblock*chart['block_inverse']
        dcoord = [chart['basis_change_inverse']*dreduction*a*chart['basis_change']
                  for a in chart['coordinate_columns']]
        dmultiplier = sum((primitive[j]*dcoord[j] for j in range(4)), sp.zeros(20))
        derivatives.append(dmultiplier)
        coordinate_derivatives.append(dcoord)
        coefficient_columns.append(characteristic_derivative(multiplier, dmultiplier))
    coefficients = (sp.Matrix.hstack(*coefficient_columns)
                    if coefficient_columns else sp.zeros(20, 0))
    return {'polynomial': polynomial, 'coefficient_derivative': coefficients,
            'multiplier': multiplier, 'multiplier_derivatives': derivatives,
            'coordinate_matrices': coord, 'coordinate_derivatives': coordinate_derivatives,
            'finite_edge_certified': True, 'window_or_as_direction_certified': False}


def main():
    from verify_finite_square_chart import frame
    x, y = frame()
    evaluation = sp.Matrix(20, 16, lambda i, j: x[i, j//4]*y[i, j%4])
    relations = sp.Matrix.hstack(*evaluation.nullspace()).T
    ell, primitive = sp.Matrix([1, 3, 9, 27]), sp.Matrix([1, 4, 16, 64])
    eta = ell
    row_change = sp.eye(6)
    row_change[0, 3] = 2
    perturbation = sp.zeros(6, 16)
    perturbation[0, 0] = 1
    directions = [row_change*relations, perturbation]
    result = primitive_tangent_data(relations, ell, primitive, directions)
    assert result['coefficient_derivative'][:, 0] == sp.zeros(20, 1)
    assert all(a == sp.zeros(20) for a in result['coordinate_derivatives'][0])
    t = result['polynomial'].gen
    roots, motions = [], []
    forms = [relations.row(j).reshape(4, 4) for j in range(6)]
    for j in range(20):
        px, py = x.row(j).T, y.row(j).T
        px, py = px/(ell.dot(px)), py/(eta.dot(py))
        jacobian = sp.Matrix.vstack(*[(a*py).T.row_join(px.T*a) for a in forms],
                                   ell.T.row_join(sp.zeros(1, 4)),
                                   sp.zeros(1, 4).row_join(eta.T))
        rhs = -sp.Matrix([(px.T*perturbation.row(i).reshape(4, 4)*py)[0]
                          for i in range(6)]+[0, 0])
        velocity = jacobian.inv()*rhs
        roots.append(primitive.dot(px))
        motions.append(primitive.dot(velocity[:4, :]))
    assert len(set(roots)) == 20
    expected_p = sp.Poly(sp.prod(t-a for a in roots), t, domain=sp.QQ)
    assert result['polynomial'] == expected_p
    expected_h = sp.Poly(-sum(motions[i]*sp.prod(t-a for j, a in enumerate(roots) if i != j)
                             for i in range(20)), t, domain=sp.QQ)
    assert result['coefficient_derivative'][:, 1] == sp.Matrix([expected_h.nth(j) for j in range(20)])
    for dcoord in result['coordinate_derivatives']:
        assert sum((ell[j]*dcoord[j] for j in range(4)), sp.zeros(20)) == sp.zeros(20)
        for i in range(4):
            for j in range(i):
                a, b = result['coordinate_matrices'][i], result['coordinate_matrices'][j]
                da, db = dcoord[i], dcoord[j]
                assert da*b+a*db-db*a-b*da == sp.zeros(20)
    try:
        primitive_tangent_data(relations, ell, ell, [])
    except ValueError as e:
        assert 'not primitive' in str(e)
    else:
        raise AssertionError('A constant element was accepted as primitive.')
    print(json.dumps({'status': 'PASS', 'field': 'QQ', 'genuine_finite_edge_length': 20,
                      'row_basis_direction_zero': 'PASS',
                      'independent_twenty_point_jacobian_motion': 'PASS',
                      'first_order_commutation_and_affine_unit': 'PASS',
                      'nonprimitive_rejection': 'PASS',
                      'window_or_as_direction_certified': False}))


if __name__ == '__main__':
    main()
