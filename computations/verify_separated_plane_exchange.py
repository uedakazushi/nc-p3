#!/usr/bin/env python3
"""Universal PBW certificate for two commuting planes and qI+X tensor Y.

All nine coefficients are independent over Q. Invertibility of the exchange
operator is needed only for the all-degree Ore/AS argument in the text.
No external coefficient table or sampled parameter values are used.
"""
from functools import cache
from itertools import product
import json
import sympy as s


def certificate():
    q = s.Symbol('q')
    X = s.Matrix(2, 2, s.symbols('x0:4'))
    Y = s.Matrix(2, 2, s.symbols('y0:4'))
    rules = {(1, 0): {(0, 1): s.Integer(1)},
             (3, 2): {(2, 3): s.Integer(1)}}
    for a, b in product(range(2), repeat=2):
        rules[(2+a, b)] = {
            (i, 2+j): X[i, b]*Y[j, a] + q*int(i == b and j == a)
            for i, j in product(range(2), repeat=2)}

    @cache
    def normal(word):
        for pos in range(len(word)-1):
            if word[pos:pos+2] in rules:
                answer = {}
                for pair, coefficient in rules[word[pos:pos+2]].items():
                    for target, value in normal(word[:pos]+pair+word[pos+2:]).items():
                        answer[target] = answer.get(target, 0) + coefficient*value
                return {t: s.expand(v) for t, v in answer.items() if s.expand(v)}
        return {word: s.Integer(1)}

    def first_at(word, pos):
        answer = {}
        for pair, coefficient in rules[word[pos:pos+2]].items():
            for target, value in normal(word[:pos]+pair+word[pos+2:]).items():
                answer[target] = answer.get(target, 0) + coefficient*value
        return {t: s.expand(v) for t, v in answer.items() if s.expand(v)}

    ambiguities = [w for w in product(range(4), repeat=3)
                   if w[:2] in rules and w[1:] in rules]
    assert len(ambiguities) == 4
    for word in ambiguities:
        assert first_at(word, 0) == first_at(word, 1), word

    d, e, f = s.symbols('d e f')
    Md, Mf = q*s.eye(2)+d*X, q*s.eye(2)+f*X
    assert (Md*Mf-Mf*Md).applyfunc(s.expand) == s.zeros(2)
    assert (Md*X-X*Md).applyfunc(s.expand) == s.zeros(2)
    # Triangularizing Y identifies the invertible Ore automorphisms.
    exchange = q*s.eye(4)+s.kronecker_product(X, s.Matrix([[d, e], [0, f]]))
    assert s.expand(exchange.det()-Md.det()*Mf.det()) == 0
    return dict(field='Q(q,x0,x1,x2,x3,y0,y1,y2,y3)',
                complete_quadratic_overlap_count=4,
                all_overlap_remainders_zero=True,
                triangular_ore_automorphisms_commute=True,
                exchange_determinant_factors_into_two_ore_determinants=True,
                scope='Universal identities; flatness, AS regularity and quantum-component membership are proved in the manuscript.')


if __name__ == '__main__':
    print(json.dumps({'status': 'PASS', **certificate()}, indent=2))
