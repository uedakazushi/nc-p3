#!/usr/bin/env python3
"""Verify new public triple-boundary image reductions, without source tables.

The Ore bridge is checked over Q[P^+-1,eta^+-1,C], including C=0.
The spectral certificates use integer characters and all primitive32 roots;
their applicability to the pinned source automorphism groups is proved in
sections/terminal_image_reductions.tex. AS regularity and the completeness of
the external source cover are structural inputs, not finite-degree tests.
"""
import json
import sympy as sp


def ore_bridge():
    P, eta, C = sp.symbols('P eta C')
    R = P*eta**4
    alpha, beta, correction = 1/(P*eta), 1/eta, -eta*C/R
    def rows(terms):
        return sp.Matrix([[row.get((i, j), 0) for i in range(4)
                           for j in range(4)] for row in terms])
    source = rows([
        {(0, 1): 1, (1, 0): -P},
        {(0, 2): 1, (2, 0): -1/P},
        {(1, 2): 1, (2, 1): -R, (3, 3): -C},
        *[{(3, j): 1, (j, 3): -1} for j in range(3)]])
    target = rows([
        {(1, 0): 1, (0, 1): -alpha},
        {(1, 3): 1, (3, 1): -beta},
        {(2, 0): 1, (0, 2): -1/alpha},
        {(2, 3): 1, (3, 2): -1/beta},
        {(0, 3): 1, (3, 0): -1},
        {(2, 1): 1, (1, 2): -alpha*beta, (3, 3): -correction}])
    H = sp.diag(1, eta, 1/eta, 1)
    moved = source*sp.kronecker_product(sp.eye(4), H.inv()).T
    charts = []
    def unit(value):
        numerator, denominator = sp.fraction(sp.cancel(value))
        for term in [numerator, denominator]:
            polynomial = sp.Poly(term, P, eta, C)
            assert len(polynomial.terms()) == 1
            assert polynomial.terms()[0][0][2] == 0
        return True
    def contains(left, right):
        columns = right.rref()[1]
        minor = right[:, columns]
        assert unit(minor.det())
        difference = left-left[:, columns]*minor.inv()*right
        assert all(sp.cancel(v) == 0 for v in difference)
        charts.append(list(columns))
    contains(source*sp.kronecker_product(H, H).T, source)
    contains(moved, target)
    contains(target, moved)
    return {'field': 'Q(P,eta,C)', 'inverted_parameters': ['P', 'eta'],
            'all_C_including_zero': True, 'all_chart_determinants_units': True,
            'automorphism_and_both_inclusions': True, 'chart_columns': charts}


def spectral_characters():
    # New cocharacters: weights, cubic character, correction positions,
    # a/s^4 sign, and final Nakayama signs. No external coefficients.
    cases = [
        ((-3, 5, -3, 1), lambda w: sum(w[:3]), [0], -1, (1, 1, 1, 1)),
        ((-3, -3, 5, 1), lambda w: sum(w[:3]), [0, 1], -1, (1, 1, 1, 1)),
        ((9, -7, 1, -3), lambda w: 3*w[2], [0], 1, (1, 1, 1, 1)),
        ((5, -3, -3, 1), lambda w: w[0]+2*w[1], [1, 2], -1, (1, 1, 1, 1)),
        ((-3, -3, 5, 1), lambda w: 2*w[0]+w[2], [0], -1, (1, 1, 1, 1)),
        ((-3, 1, 1, 1), lambda w: w[0]+2*w[1], [0], 1, (-1, 1, 1, -1)),
        ((1, 1, -3, 1), lambda w: 2*w[0]+w[2], [2], 1, (1, 1, -1, -1))]
    for weights, cubic, positions, sign, result in cases:
        assert cubic(weights)+weights[3] == 0
        assert all(weights[j]+3*weights[3] == 0 for j in positions)
        for k in range(1, 32, 2):
            # s=zeta32^k, a=sign*s^4; -1=zeta32^16.
            a_exponent = 4*k+(16 if sign == -1 else 0)
            nu = [a_exponent]*3+[a_exponent+16]
            assert [(nu[j]-4*k*weights[j]) % 32 for j in range(4)] == [
                0 if value == 1 else 16 for value in result]
    # Isolated certificate H=r diag(1,-1,a^2,a^-1), r^4=a.
    # chi=a^-1*r^4=1. Exponents of a in H^4:1,1,9,-3.
    assert [e % 8 for e in [1, 1, 9, -3]] == [1, 1, 1, 5]
    return {'cocharacters': len(cases), 'primitive32_roots_per_case': 16,
            'all_quartic_characters_one': True,
            'all_spectral_outputs_CY_or_two_plus_two_minus': True,
            'isolated_finite_character_certificate': True}


if __name__ == '__main__':
    print(json.dumps({'status': 'PASS', 'ore_bridge': ore_bridge(),
                      'spectral_characters': spectral_characters()}, indent=2))
