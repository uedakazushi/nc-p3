"""Exact geometric component membership for monic degree20 no-simple polynomials.

The four coefficient-space components have P=g**2*h**3 with deg(h)=0,2,4,6.
This does not count components of an edge or AS locus pulled back from that
coefficient space. Geometric membership may require factors over an extension.
"""
import json
import sympy as sp


def no_simple_factor_types(poly):
    if not isinstance(poly, sp.Poly) or len(poly.gens) != 1:
        raise ValueError('Supply a univariate SymPy polynomial.')
    if any(not coefficient.is_Rational for coefficient in poly.all_coeffs()):
        raise ValueError('Use exact QQ coefficients, without floating point.')
    try:
        poly = poly.set_domain(sp.QQ).monic()
    except (sp.PolynomialError, sp.CoercionFailed) as e:
        raise ValueError('Use exact QQ coefficients.') from e
    if poly.degree() != 20:
        raise ValueError('This certificate concerns degree20.')
    multiplicities = [(multiplicity, factor.degree())
                      for factor, multiplicity in poly.sqf_list()[1]]
    possible = {0}
    for m, count in multiplicities:
        choices = [b for b in range(m//3+1) if b % 2 == m % 2]
        for _ in range(count):
            possible = {x+y for x in possible for y in choices if x+y <= 6}
    assert possible <= {0, 2, 4, 6}
    types = [(20-3*b)//2 for b in sorted(possible)]
    result = list(zip(types, sorted(possible)))
    no_simple = ((poly.diff()**2).rem(poly).is_zero)
    assert bool(result) == no_simple
    return {'types': result, 'root_multiplicity_counts': sorted(multiplicities),
            'no_simple_root': no_simple, 'field': 'QQ',
            'membership': 'geometric over the algebraic closure',
            'rational_factors_for_every_type_certified': False,
            'edge_or_as_components_classified': False}


def primitive_polynomial(multiplier, unit):
    multiplier, unit = sp.Matrix(multiplier), sp.Matrix(unit)
    if multiplier.shape != (20, 20) or unit.shape != (20, 1):
        raise ValueError('Use a20-dimensional multiplication representation.')
    if any(not a.is_Rational for m in [multiplier, unit] for a in m):
        raise ValueError('Use exact QQ coefficients.')
    powers = [unit]
    for _ in range(19):
        powers.append(multiplier*powers[-1])
    if sp.Matrix.hstack(*powers).to_DM().rank() != 20:
        raise ValueError('The supplied element is not primitive.')
    return multiplier.charpoly().as_poly().set_domain(sp.QQ)


def main():
    from verify_finite_edge_trace_square import monogenic, rectangle
    t = sp.Symbol('t')
    checks = []
    for a, b in [(10, 0), (7, 2), (4, 4), (1, 6)]:
        g = sp.prod(t-i for i in range(a))
        h = sp.prod(t-100-i for i in range(b))
        p = sp.Poly(g**2*h**3, t)
        assert no_simple_factor_types(p)['types'] == [(a, b)]
        checks.append({'generic_type': [a, b], 'unique': True})
    assert no_simple_factor_types(sp.Poly(t**20, t))['types'] == [(10, 0), (7, 2), (4, 4), (1, 6)]
    # Type(4,4) needs unequal choices at the conjugate roots of t**2+1.
    nonsplit = sp.Poly((t**2+1)**9*t**2, t)
    assert no_simple_factor_types(nonsplit)['types'] == [(7, 2), (4, 4), (1, 6)]
    for p in [sp.Poly(t**20-1, t), sp.Poly(t**11*sp.prod(t-i for i in range(1, 10)), t)]:
        assert no_simple_factor_types(p)['types'] == []
    matrices, _ = monogenic(nonsplit)
    p = primitive_polynomial(matrices[1], sp.eye(20)[:, 0])
    assert p.all_coeffs() == nonsplit.all_coeffs()
    # A noncurvilinear complete intersection cannot be covered by this atlas.
    matrices, _ = rectangle(4, 5)
    try:
        primitive_polynomial(matrices[1]+matrices[5], sp.eye(20)[:, 0])
    except ValueError as e:
        assert 'not primitive' in str(e)
    else:
        raise AssertionError('Nonprimitive element accepted.')
    print(json.dumps({'status': 'PASS', 'field': 'QQ', 'generic_checks': checks,
                      'all_four_meet_at_t20': True,
                      'nonsplit_geometric_membership': [[7, 2], [4, 4], [1, 6]],
                      'primitive_certificate_and_rejection': 'PASS',
                      'edge_or_as_components_classified': False}))


if __name__ == '__main__':
    main()
