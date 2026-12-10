#!/usr/bin/env python3
"""Certify the two-plane residual's split limit from an external top tensor.

Input: {"tensor": [256 expressions in Q(i,sqrt(2))]} in lexicographic
order. The fixed external source supplies the original all-degree AS
proof. No source coefficient table or top tensor is retained here.
This checks an actual one-parameter diagonal degeneration, all split
regularity hypotheses, semisimple repeated Bell invariants, and good-prime
tangent/orbit bounds. Component membership uses the manuscript's separate
classification and smoothness arguments, not finite-degree AS tests.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM

from verify_external_finite_window import linear_certificate


def certificate(data):
    field = sp.QQ.algebraic_field(sp.I, sp.sqrt(2))
    words = list(product(range(4), repeat=4))
    index = {q: j for j, q in enumerate(words)}
    expressions = [sp.sympify(v) for v in data['tensor']]
    assert len(expressions) == 256
    assert all(not v.free_symbols and not v.has(sp.Float) for v in expressions)
    w = [field.from_sympy(v) for v in expressions]
    degrees = [sum(a < 2 for a in q) for q in words]
    assert {d for d, v in zip(degrees, w) if v} == {2, 4}
    nu = [field.from_sympy(v) for v in [sp.I, sp.I, -sp.I, -sp.I]]
    assert all(w[index[q[-1:]+q[:-1]]] == -nu[q[-1]]*v
               for q, v in zip(words, w))
    limit = [v if d == 2 else field.zero for d, v in zip(degrees, w)]

    def matrix(rows):
        return DM(rows, (len(rows), len(rows[0])), field).to_sparse()

    def flatten(tensor, pos):
        values = [tensor[index[q[-pos:]+q[:-pos] if pos else q]] for q in words]
        return matrix([values[j:j+16] for j in range(0, 256, 16)])

    pure_determinants = []
    for tensor in [w, limit]:
        assert all(flatten(tensor, pos).rank() == 6 for pos in range(4))
    for slot in range(4):
        outside = [j for j in range(4) if j != slot]
        rows = []
        for a in range(4):
            row = []
            for q in product(range(4), repeat=3):
                full = [0]*4
                full[slot] = a
                for j, b in zip(outside, q):
                    full[j] = b
                row.append(limit[index[tuple(full)]])
            rows.append(row)
        assert matrix(rows).rank() == 4
    for pos in range(4):
        cut = flatten(limit, pos)
        profile = []
        for degree in range(3):
            columns = [4*a+b for a, b in product(range(4), repeat=2)
                       if int(a >= 2)+int(b >= 2) == degree]
            part = cut.extract(range(16), columns)
            profile.append(part.rank())
            if degree != 1:
                row = next(row for row in part.to_list() if any(row))
                det = matrix([row[:2], row[2:]]).det()
                assert det
                pure_determinants.append(str(field.to_sympy(det)))
        assert profile == [1, 4, 1]

    bits = list(product(range(2), repeat=4))
    p = {q: limit[index[tuple(q[j]+2*(j % 2) for j in range(4))]] for q in bits}
    cuts = []
    for pos in range(2):
        values = [p[q[-pos:]+q[:-pos] if pos else q] for q in bits]
        cuts.append(matrix([values[j:j+4] for j in range(0, 16, 4)]))
    assert [m.det() for m in cuts] == [-field.one]*2
    eps = [[0, 1], [-1, 0]]
    j = matrix([[field(eps[a][c]*eps[b][d]) for c, d in product(range(2), repeat=2)]
                for a, b in product(range(2), repeat=2)])
    adjoint = j*cuts[0].transpose()*j*cuts[0]
    identity = DM.eye(4, field)
    assert adjoint.charpoly() == list(map(field, [1, -8, 14, -8, 1]))
    assert ((adjoint-identity)*(adjoint*adjoint-adjoint.scalarmul(field(6))
                               +identity)).is_zero_matrix
    # Primitive element i+sqrt(2) maps to 22+14=36 in F_97.
    prime, residue = 97, 36
    def reduce_coefficients(coefficients):
        answer = 0
        for coefficient in coefficients:
            rational = sp.Rational(coefficient)
            assert int(rational.q) % prime
            answer = (answer*residue + int(rational.p)*pow(int(rational.q), -1, prime)) % prime
        return answer
    assert reduce_coefficients(field.mod.to_list()) == 0
    assert reduce_coefficients(field.from_sympy(sp.I).to_list()) == 22
    assert reduce_coefficients(field.from_sympy(sp.sqrt(2)).to_list()) == 14
    reduced = [reduce_coefficients(value.to_list()) for value in limit]
    linear = linear_certificate({'prime': prime, 'tensor': reduced})
    assert linear['affine_tangent_dimension_upper_bound'] == 76
    assert linear['affine_orbit_dimension_lower_bound'] == 60
    assert linear['opposite_rank_lower_bound'] == 14
    return {'field': str(field), 'diagonal_weights': [1, 1, 0, 0],
            'source_weights': [2, 4], 'family': 'w_2+t^2*w_4',
            'all_four_source_and_limit_adjacent_ranks': [6]*4,
            'all_one_letter_ranks': [4]*4, 'all_color_profiles': [1, 4, 1],
            'pure_form_determinants': pure_determinants,
            'alternating_cut_determinants': [-1, -1],
            'adjoint_characteristic_polynomial': '(z-1)^2*(z^2-6*z+1)',
            'squarefree_annihilator': '(z-1)*(z^2-6*z+1)',
            'good_reduction': linear,
            'scope': 'Split PBW theorem supplies all-degree AS at zero; the external source supplies it away from zero. Repeated-surface classification and smoothness supply component membership.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps({'status': 'PASS', **certificate(json.loads(Path(args.input).read_text()))},
                     indent=2))
