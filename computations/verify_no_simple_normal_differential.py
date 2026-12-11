"""Exact QQ normal differential for the no-simple monogenic locus.

This certificate concerns coefficient space and supplied tangent directions.
It does not certify an AS deformation or reducedness of a window component.
"""
import json
import sympy as sp


def normal_differential(poly):
    """Return d rem((P')**2,P) at a monic polynomial without simple roots."""
    if not isinstance(poly, sp.Poly) or len(poly.gens) != 1:
        raise ValueError('Supply a univariate polynomial over QQ.')
    if any(not a.is_Rational for a in poly.all_coeffs()):
        raise ValueError('Use exact QQ coefficients.')
    p = poly.set_domain(sp.QQ)
    if p.degree() < 2 or p.LC() != 1:
        raise ValueError('Use a monic polynomial of degree at least two.')
    q, remainder = divmod(p.diff()**2, p)
    if not remainder.is_zero:
        raise ValueError('The base polynomial must have no simple roots.')
    t, n = p.gen, p.degree()
    columns = []
    for j in range(n):
        h = sp.Poly(t**j, t, domain=sp.QQ)
        value = (2*p.diff()*h.diff()-q*h).rem(p)
        columns.append(sp.Matrix([value.nth(i) for i in range(n)]))
    matrix = sp.Matrix.hstack(*columns)
    multiplicities = [(m, factor.degree()) for factor, m in p.sqf_list()[1]]
    expected_rank = sum(count*(1 if m == 2 else 2) for m, count in multiplicities)
    local_dimension = sum(count*(m//2) for m, count in multiplicities)
    assert matrix.to_DM().rank() == expected_rank
    # Infinitesimal changes of primitive element are tangent to this locus.
    changes = []
    for j in range(n):
        v = (p.diff()*sp.Poly(t**j, t)).rem(p)
        changes.append(sp.Matrix([v.nth(i) for i in range(n)]))
    assert matrix*sp.Matrix.hstack(*changes) == sp.zeros(n)
    return {'matrix': matrix, 'rank': expected_rank,
            'tangent_dimension': n-expected_rank,
            'local_dimension': local_dimension,
            'smooth_in_coefficient_space': all(m <= 4 for m, _ in multiplicities)}


def normal_on_allowed_tangents(poly, coefficient_derivative, constraint_jacobian):
    """Restrict the normal differential to the supplied linear tangent kernel.

coefficient_derivative has n rows and d columns; the constraints have d
columns. A positive rank is only a first-order test. The user of this
function must separately prove that these are the actual reduced-component
tangents (or smooth-atlas tangents) before invoking the escape theorem.
"""
    normal = normal_differential(poly)['matrix']
    derivative, constraints = map(sp.Matrix, (coefficient_derivative, constraint_jacobian))
    if derivative.rows != normal.cols or constraints.cols != derivative.cols:
        raise ValueError('Incompatible coefficient and tangent matrices.')
    if any(not x.is_Rational for a in (derivative, constraints) for x in a):
        raise ValueError('Use exact QQ coefficients.')
    basis = constraints.nullspace()
    tangent = sp.Matrix.hstack(*basis) if basis else sp.zeros(derivative.cols, 0)
    induced = normal*derivative*tangent
    return {'matrix': induced, 'rank': induced.to_DM().rank(),
            'as_or_component_escape_certified': False}


def characteristic_derivative(multiplier, direction):
    """Exact coefficient derivative of det(t I-M) in ascending order.

Newton identities avoid symbolic inversion. No assertion that M+epsilon*dM
comes from an actual finite-edge family is made.
"""
    m, dm = map(sp.Matrix, (multiplier, direction))
    n = m.rows
    if m.shape != (n, n) or dm.shape != (n, n) or not n:
        raise ValueError('Supply two equally sized nonempty square matrices.')
    if any(not x.is_Rational for a in (m, dm) for x in a):
        raise ValueError('Use exact QQ coefficients.')
    coefficients = m.charpoly().all_coeffs()
    powers, traces, dtraces = sp.eye(n), [sp.Integer(n)], [sp.Integer(0)]
    for j in range(1, n+1):
        dtraces.append(j*sp.trace(powers*dm))
        powers = powers*m
        traces.append(sp.trace(powers))
    derivatives = [sp.Integer(0)]
    for k in range(1, n+1):
        derivatives.append(-sum(derivatives[k-j]*traces[j]
                               + coefficients[k-j]*dtraces[j]
                               for j in range(1, k+1))/k)
    return sp.Matrix(list(reversed(derivatives[1:])))


def main():
    t, eps = sp.symbols('t eps')
    for m in range(2, 21):
        result = normal_differential(sp.Poly(t**m, t))
        expected = sp.zeros(m)
        expected[m-2, 0] = -m*m
        expected[m-1, 1] = -m*(m-2)
        assert result['matrix'] == expected
        assert result['smooth_in_coefficient_space'] == (m <= 4)
    # Check polynomial division before extracting the epsilon coefficient.
    for m in (2, 3, 4, 5, 20):
        h = sum((j+1)*t**j for j in range(m))
        p = sp.Poly(t**m+eps*h, t, domain=sp.QQ[eps])
        remainder = (p.diff()**2).rem(p)
        actual = sp.Matrix([sp.expand(remainder.nth(j)).coeff(eps, 1) for j in range(m)])
        expected = normal_differential(sp.Poly(t**m, t))['matrix']*sp.Matrix(range(1, m+1))
        assert actual == expected
    samples = [
        ('ten_double', sp.prod(t-j for j in range(10))**2, 10, 10, True),
        ('seven_double_two_triple', sp.prod(t-j for j in range(7))**2*(t-10)**3*(t-11)**3, 11, 9, True),
        ('four_double_four_triple', sp.prod(t-j for j in range(4))**2*sp.prod(t-10-j for j in range(4))**3, 12, 8, True),
        ('one_double_six_triple', t**2*sp.prod(t-10-j for j in range(6))**3, 13, 7, True),
        ('five_quadruple', sp.prod(t-j for j in range(5))**4, 10, 10, True),
        ('four_quintuple', sp.prod(t-j for j in range(4))**5, 8, 8, False),
        ('nonsplit_two_nine_and_double', (t*t+1)**9*t**2, 5, 9, False),
        ('one_fat_twenty', t**20, 2, 10, False),
    ]
    report = []
    for name, expression, rank, dimension, smooth in samples:
        result = normal_differential(sp.Poly(expression, t))
        assert (result['rank'], result['local_dimension'], result['smooth_in_coefficient_space']) == (rank, dimension, smooth)
        report.append({'sample': name, 'rank': rank, 'local_dimension': dimension,
                       'tangent_dimension': 20-rank, 'smooth': smooth})
    p = sp.Poly(t**20, t)
    free = normal_on_allowed_tangents(p, sp.eye(20), sp.zeros(0, 20))
    constrained = normal_on_allowed_tangents(p, sp.eye(20), sp.eye(20)[:2, :])
    assert free['rank'] == 2 and constrained['rank'] == 0
    from verify_finite_edge_trace_square import monogenic
    for expression in (t**20, (t*t+1)**9*t*t):
        p = sp.Poly(expression, t)
        matrices, _ = monogenic(p)
        m = matrices[1]
        for j in (0, 1, 7, 19):
            dm = sp.zeros(20)
            dm[j, 19] = -1
            assert characteristic_derivative(m, dm) == sp.eye(20)[:, j]
        change = sp.zeros(20)
        change[0, 1] = 2
        change[7, 3] = -3
        assert characteristic_derivative(m, change*m-m*change) == sp.zeros(20, 1)
    m = sp.Matrix([[1, 2, 0], [0, -1, 3], [4, 0, 2]])
    dm = sp.Matrix([[1, 0, 2], [0, 3, 0], [-1, 0, 4]])
    actual = (m+eps*dm).charpoly(t).as_expr()
    assert characteristic_derivative(m, dm) == sp.Matrix([
        sp.expand(actual).coeff(t, j).coeff(eps, 1) for j in range(3)])
    try:
        normal_differential(sp.Poly(t**20-1, t))
    except ValueError as e:
        assert 'no simple roots' in str(e)
    else:
        raise AssertionError('A reduced polynomial was accepted at the zero locus.')
    print(json.dumps({'status': 'PASS', 'field': 'QQ', 'samples': report,
                      'all_local_multiplicities_2_to_20': 'PASS',
                      'direct_dual_number_division': 'PASS',
                      'primitive_changes_annihilated': 'PASS',
                      'multiplication_matrix_coefficient_derivative': 'PASS',
                      'as_or_component_escape_certified': False}))


if __name__ == '__main__':
    main()
