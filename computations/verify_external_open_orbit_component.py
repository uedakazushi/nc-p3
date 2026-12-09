#!/usr/bin/env python3
"""Exact rank, line and moment-balance certificate for external six rows.

Input: relations, six rows of length16 over Q(i). No private relation or
tensor table is retained or printed. Reconstruct the highest intersection
from all480 equations, the full two-cut tangent, and the four-position
orbit. The distinguished letter is0. Recover the count-three transverse
direction canonically, then check the entire rational line, not samples.
All-degree AS, orbit exhaustiveness and component maximality are separate
manuscript arguments; AS of the supplied anchor is an external hypothesis.
"""
import argparse
from collections import defaultdict
from itertools import combinations, product
import json
from pathlib import Path
import sympy as sp


K = sp.QQ_I
WORDS = list(product(range(4), repeat=4))
INDEX = {q: j for j, q in enumerate(WORDS)}


def dm(matrix, field=K):
    return matrix.to_DM().convert_to(field)


def normalize(vector):
    return (vector / next(x for x in vector if x != 0)).applyfunc(sp.cancel)


def flatten(vector, order):
    return vector[[INDEX[tuple(q[order.index(j)] for j in range(4))]
                   for q in WORDS], :].reshape(16, 16)


def orbit(vector):
    return sp.Matrix([[vector[INDEX[q[:p] + (b,) + q[p+1:]]]
                       if q[p] == a else 0
                       for p, a, b in product(range(4), repeat=3)]
                      for q in WORDS])


def central_reduction(R, phases):
    """Verify a central twist and the intrinsic cubic rotation spectrum."""
    H = sp.diag(1, *[-sp.sympify(x) for x in phases[1:]])
    assert dm(R.col_join(R*sp.kronecker_product(H, H).T)).rank() == 6
    S = R*sp.kronecker_product(sp.eye(4), H.inv()).T
    comm = sp.zeros(3, 16)
    for j in range(1, 4):
        comm[j-1, j] = 1
        comm[j-1, 4*j] = -1
    assert dm(S.col_join(comm)).rank() == 6
    Q = S[:, [4*j+k for j, k in product(range(1, 4), repeat=2)]]
    Q = Q[list(dm(Q.T).rref()[1]), :]
    assert Q.shape == (3, 9)
    # No central quadratic correction remains: it is a tensor product.
    lift = sp.zeros(3, 16)
    for n, col in enumerate([4*j+k for j, k in product(range(1, 4), repeat=2)]):
        lift[:, col] = Q[:, n]
    assert dm(S.col_join(lift)).rank() == 6
    ann = dm(Q).nullspace().transpose().to_Matrix()
    words = list(product(range(3), repeat=3))
    index = {q: j for j, q in enumerate(words)}
    equations = [[ann[3*q[p]+q[p+1], n]
                  if q[2 if p == 0 else 0] == b else 0 for q in words]
                 for p, b, n in product(range(2), range(3), range(6))]
    f = dm(sp.Matrix(equations)).nullspace().transpose().to_Matrix()
    assert f.shape == (27, 1) and dm(f.reshape(3, 9)).rank() == 3
    rotation = []
    for a in range(3):
        j = next(j for j, q in enumerate(words) if q[0] == a and f[j])
        value = sp.cancel(f[index[words[j][1:]+words[j][:1]]] / f[j])
        assert all(sp.cancel(f[index[q[1:]+q[:1]]] - value*f[j]) == 0
                   for j, q in enumerate(words) if q[0] == a)
        rotation.append(value)
    X = sp.Symbol('X')
    return {'central_variable_after_twist': True,
            'ternary_cubic_intersection_dimension': 1,
            'ternary_cubic_rotation_characteristic_polynomial':
                str(sp.expand(sp.prod(X-v for v in rotation)))}


def certificate(data):
    R = sp.Matrix([[sp.sympify(x) for x in row]
                   for row in data['relations']])
    assert R.shape == (6, 16) and dm(R).rank() == 6
    assert all(not x.has(sp.Float) and not x.free_symbols for x in R)
    ann = dm(R).nullspace().transpose().to_Matrix()
    equations = []
    for p in range(3):
        rest = [j for j in range(4) if j not in (p, p+1)]
        for ab in product(range(4), repeat=2):
            for n in range(10):
                equations.append([
                    ann[4*q[p]+q[p+1], n]
                    if tuple(q[j] for j in rest) == ab else 0
                    for q in WORDS])
    top = dm(sp.Matrix(equations)).nullspace().transpose().to_Matrix()
    assert top.shape == (256, 1)
    W = normalize(top)
    cuts = []
    equations = []
    for order in [(0, 1, 2, 3), (1, 2, 3, 0)]:
        M = flatten(W, order)
        assert dm(M).rank() == 6
        left = dm(M.T).nullspace().to_Matrix()
        right = dm(M).nullspace().transpose().to_Matrix()
        equations.extend([
            [left[a, 4*q[order[0]]+q[order[1]]] *
             right[4*q[order[2]]+q[order[3]], b] for q in WORDS]
            for a, b in product(range(10), repeat=2)])
        cuts.append((M, order))
    L = sp.Matrix(equations)
    O = orbit(W)
    assert dm(L).rank() == 195 and dm(O).rank() == 60
    assert L*O == sp.zeros(200, 64)
    columns = [j for j, q in enumerate(WORDS) if q.count(0) == 3]
    kernel = dm(L[:, columns]).nullspace().transpose().to_Matrix()
    assert kernel.shape == (12, 1)
    v = sp.zeros(256, 1)
    for j, col in enumerate(columns):
        v[col] = kernel[j]
    v = normalize(v)
    assert dm(O.row_join(v)).rank() == 61
    assert all(q.count(0) == 1 for q, x in zip(WORDS, W) if x)
    t = sp.Symbol('t')
    determinants = []
    family_cuts = []
    for M, order in cuts:
        cc = list(dm(M).rref()[1])
        rr = list(dm(M[:, cc].T).rref()[1])
        F = M + t*flatten(v, order)
        family_cuts.append(F)
        J = F.extract(rr, cc)
        other_r = [j for j in range(16) if j not in rr]
        other_c = [j for j in range(16) if j not in cc]
        det = sp.factor(J.det())
        assert det != 0 and not det.free_symbols
        schur = (F.extract(other_r, other_c) - F.extract(other_r, cc) *
                 J.inv() * F.extract(rr, other_c))
        assert all(sp.cancel(x) == 0 for x in schur)
        determinants.append(str(det))
    field = K.frac_field(t)
    # Both consecutive relation images coincide over the full rational line.
    assert dm(family_cuts[0].row_join(family_cuts[1]), field).rank() == 6
    assert dm(orbit(W+v)).rank() == 61
    phases = []
    for a in range(4):
        j = next(j for j, q in enumerate(WORDS) if q[0] == a and W[j])
        phase = sp.cancel(W[INDEX[WORDS[j][1:]+WORDS[j][:1]]] / W[j])
        assert sp.simplify(phase*sp.conjugate(phase)) == 1
        for V in [W, v]:
            assert all(sp.simplify(V[INDEX[q[1:]+q[:1]]] - phase*V[j]) == 0
                       for j, q in enumerate(WORDS) if q[0] == a)
        phases.append(str(phase))
    support = [q for q, x in zip(WORDS, W) if x]
    assert not any(sum(a != b for a, b in zip(q, r)) == 1
                   for q, r in combinations(support, 2))
    factors = {(1, 3, 0, 0): sp.Integer(1),
               (1, 1, 0, 2): sp.Rational(1, 3),
               (1, 0, 2, 1): sp.Rational(2, 3)}
    masses = defaultdict(lambda: sp.Integer(0))
    marginal = sp.zeros(4, 4)
    for q, x in zip(WORDS, W):
        if not x:
            continue
        degree = tuple(q.count(a) for a in range(4))
        mass = sp.simplify(x*sp.conjugate(x))
        masses[degree] += mass
        for p in range(4):
            marginal[p, q[p]] += mass*factors[degree]
    assert dict(masses) == {(1, 3, 0, 0): 4, (1, 1, 0, 2): 12,
                            (1, 0, 2, 1): 12}
    assert marginal == sp.ones(4, 4)*4
    comparison = {}
    if 'comparison_relations' in data:
        # An external relation family can be identified with the entire
        # already certified line. No external rows are built into this file.
        supplied = sp.Matrix([[sp.sympify(x, locals={'t': t}) for x in row]
                              for row in data['comparison_relations']])
        assert supplied.shape == (6, 16)
        assert all(not x.has(sp.Float) and x.free_symbols <= {t} for x in supplied)
        chart = list(dm(R).rref()[1])
        minor = supplied[:, chart]
        determinant = sp.factor(minor.det())
        assert determinant != 0 and not determinant.free_symbols
        assert all(not sp.fraction(sp.cancel(x))[1].has(t) for x in supplied)
        def error(vector):
            f = flatten(vector, (0, 1, 2, 3))
            return (f-f[:, chart]*minor.inv()*supplied).applyfunc(sp.cancel)
        base_error, line_error = error(W), error(v)
        entry = next(j for j, value in enumerate(line_error.subs(t, 1)) if value != 0)
        scale = sp.cancel(-base_error[entry].subs(t, 1)/line_error[entry].subs(t, 1))
        assert scale != 0 and not scale.free_symbols
        assert error(W+scale*t*v) == sp.zeros(16, 16)
        comparison = {'external_relation_line_comparison': True,
                      'external_parameter_scale': str(scale),
                      'external_constant_chart': chart,
                      'external_chart_determinant': str(determinant)}
    return {'coefficient_field': 'Q(i), Q(i)(t)',
            'highest_intersection_dimension': 1,
            'affine_tangent_dimension': 61,
            'affine_anchor_orbit_dimension': 60,
            'affine_orbit_and_line_dimension': 61,
            'affine_nonzero_line_orbit_dimension': 61,
            'line_adjacent_pivot_determinants': determinants,
            'line_all_Schur_residuals_zero': True,
            'line_consecutive_relation_images_equal': True,
            'common_twisted_rotation_phases': phases,
            'support_size': len(support),
            'balanced_single_site_Gram_diagonal': [4, 4, 4, 4],
            'balanced_single_site_Gram_off_diagonal_zero': True,
            **comparison,
            **central_reduction(R, phases),
            'limits': 'Anchor AS is a fixed external input. All-degree flatness, '
                      'closed orbit, two AS orbits and component maximality '
                      'are the separate structural proof in the manuscript.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps({'status': 'PASS', **certificate(
        json.loads(Path(args.input).read_text()))}, indent=2))
