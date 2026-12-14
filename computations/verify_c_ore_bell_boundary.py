#!/usr/bin/env python3
"""Exact certificates for the public C Ore family and its Bell boundary.

All built-in data are generated from the manuscript's public relations.
Optional --cn-input supplies six private CN1 rows; those rows are never
printed or retained here. The script verifies tensor identities, the full
second-order obstruction, two curve directions, and a rank bound at K1.
All-degree AS, component membership and the completed local ring require
the separate manuscript proof; they are not inferred from finite jets.
"""
import argparse
from collections import defaultdict
from itertools import product, combinations_with_replacement
import json
from pathlib import Path

import sympy as sp

from verify_external_relation_deformations import K, mat, mk, null, piv, sub, cols, flat, words, ix
from verify_external_relation_families import top_equations, orbit_matrix
from verify_external_finite_window import linear_certificate
from verify_split_spectral_line import line_tensor, multiply, torus, A as BELL_A


def relation_matrix(terms):
    return sp.Matrix([[row.get(q, 0) for q in product(range(4), repeat=2)] for row in terms])


def ore_relations(parameter):
    # Letters (u,b,c,t).
    return relation_matrix([
        {(1, 1): 1, (2, 2): 1},
        {(0, 1): 1, (1, 0): -1},
        {(0, 2): 1, (2, 0): 1, (3, 3): -parameter},
        {(3, 0): 1, (0, 3): -1},
        {(3, 1): 1, (1, 3): -1},
        {(3, 2): 1, (2, 3): -1},
    ])


def top(relations):
    result = null(top_equations(null(mat(relations.tolist())).to_Matrix()))
    assert result.shape == (256, 1)
    return result


def boundary_family(tau):
    # Letters (p,q,v,b), all new public deformation coefficients.
    return relation_matrix([
        {(0, 1): 1, (1, 0): 1},
        {(3, 0): 1, (0, 3): -1},
        {(3, 1): 1, (1, 3): 1},
        {(2, 2): 1, (3, 3): sp.I},
        {(0, 2): 1, (2, 0): 1, (3, 3): tau},
        {(1, 2): 1, (2, 1): 1, (0, 2): tau**2,
         (2, 0): tau**2, (0, 0): -2*sp.I*tau},
    ])


def compare_rows(first, second):
    a, b = mat(first.tolist()), mat(second.tolist())
    assert len(piv(a)) == len(piv(b)) == len(piv(a.vstack(b))) == 6


def verify_boundary(cn_input):
    tau = sp.Symbol('tau', nonzero=True)
    family = boundary_family(tau)
    scaling = sp.diag(tau**-1, tau**-3, 1, 1)
    row_scaling = sp.diag(tau**4, tau, tau**3, 1, tau, tau**3)
    assert (row_scaling*family.subs(tau, 1)*sp.kronecker_product(scaling, scaling)
            - family).applyfunc(sp.expand) == sp.zeros(6, 16)
    chart = [1, 2, 3, 6, 7, 10]
    determinant = sp.factor(family[:, chart].det())
    assert determinant != 0 and not determinant.free_symbols
    # q -> -q is an automorphism of the special fiber; its right twist
    # makes q central. In that twist (u,b,c,t)=(p,sqrt(i)*b,v,q).
    special = family.subs(tau, 0)
    h = sp.diag(1, -1, 1, 1)
    compare_rows(special, special*sp.kronecker_product(h, h))
    alpha = (1+sp.I)/sp.sqrt(2)
    basis = sp.Matrix([[1, 0, 0, 0], [0, 0, 0, alpha],
                       [0, 0, 1, 0], [0, 1, 0, 0]])
    compare_rows(special*sp.kronecker_product(sp.eye(4), h),
                 ore_relations(0)*sp.kronecker_product(basis, basis))
    if cn_input:
        data = json.loads(Path(cn_input).read_text())
        source = sp.Matrix([[sp.sympify(x) for x in row] for row in data['relations']])
        assert source.shape == (6, 16)
        # p=x+i*y, q=x-i*y, v=z+i*p, b=t.
        change = sp.Matrix([[1, sp.I, 0, 0], [1, -sp.I, 0, 0],
                            [sp.I, -1, 1, 0], [0, 0, 0, 1]])
        compare_rows(source, family.subs(tau, 1)*sp.kronecker_product(change, change))
    return {'constant_relation_chart': chart, 'determinant': str(determinant),
            'all_six_Laurent_identities': True,
            'special_fiber_right_twist_is_K0': True,
            'external_CN_comparison': 'verified' if cn_input else 'not requested'}


def schur_data(w):
    cuts = []
    for order in [(0, 1, 2, 3), (1, 2, 3, 0)]:
        matrix = flat(w, order)
        cs = piv(matrix)
        rs = piv(cols(matrix, cs).transpose())
        assert len(cs) == len(rs) == 6
        others_r = [j for j in range(16) if j not in rs]
        others_c = [j for j in range(16) if j not in cs]
        inverse = sub(matrix, rs, cs).inv()
        cb = (sub(matrix, others_r, cs)*inverse).to_list()
        ab = (inverse*sub(matrix, rs, others_c)).to_list()
        left = [[K.zero]*16 for _ in range(10)]
        right = [[K.zero]*10 for _ in range(16)]
        for j in range(10):
            left[j][others_r[j]] = K.one
            right[others_c[j]][j] = K.one
            for k in range(6):
                left[j][rs[k]] = -cb[j][k]
                right[cs[k]][j] = -ab[k][j]
        linear = mk([[left[j][4*q[order[0]]+q[order[1]]]
                      *right[4*q[order[2]]+q[order[3]]][k] for q in words]
                     for j, k in product(range(10), repeat=2)])
        cuts.append((order, rs, cs, inverse, mk(left), mk(right), linear))
    return cuts


def bell_curve():
    # Source letters (u,t,b,c); output is reordered to (u,b,c,t).
    a = sp.Symbol('a', nonzero=True)
    target = line_tensor(sp.I, multiply(torus(a, sp.Integer(1)), BELL_A))
    r = sp.sqrt(2)
    factors = [[1, sp.I, (-1-sp.I)/r, 1],
               [-sp.I, -sp.I, (1-sp.I)/r, 1],
               [sp.I, -sp.I, (1+sp.I)/r, 1],
               [sp.I, 1, (1-sp.I)/r, 1]]
    permutations = [(0, 1, 2, 3)]*2 + [(1, 0, 2, 3)]*2
    curve = []
    for word in words:
        old = tuple([0, 2, 3, 1][x] for x in word)
        moved = tuple(permutations[j][old[j]] for j in range(4))
        factor = sp.prod(factors[j][old[j]] for j in range(4))
        curve.append(sp.simplify(target.get(moved, sp.S.Zero)/factor))
    return a, curve


def verify_local():
    W = top(ore_relations(0))
    w = [row[0] for row in W.to_list()]
    cuts = schur_data(w)
    L = cuts[0][-1].vstack(cuts[1][-1])
    O = orbit_matrix(W)
    O = cols(O, piv(O))
    assert 256-len(piv(L)) == 67 and O.shape[1] == 59
    assert (L*O).is_zero_matrix
    groups = defaultdict(list)
    for j, word in enumerate(words):
        groups[(word.count(0)-1, word.count(3)-1)].append(j)
    slices, weights = [], []
    for weight, ids in sorted(groups.items()):
        kernel = null(cols(L, ids)).to_list()
        width = len(kernel[0])
        lifted = [[K.zero]*width for _ in words]
        for j, index in enumerate(ids):
            lifted[index] = kernel[j]
        lifted = mk(lifted)
        selected = [j-O.shape[1] for j in piv(O.hstack(lifted)) if j >= O.shape[1]]
        for j in selected:
            slices.append(cols(lifted, [j]))
            weights.append(weight)
    expected_weights = [(-1, 0), (-1, 2), (0, -1), (0, 0),
                        (0, 2), (1, 1), (2, -1), (2, 0)]
    assert weights == expected_weights
    S = slices[0].hstack(*slices[1:])
    assert len(piv(O.hstack(S))) == 67
    sl = S.to_list()
    pairs = list(combinations_with_replacement(range(8), 2))
    quadratics = []
    for order, rs, cs, inverse, left, right, _ in cuts:
        matrices = [flat([sl[j][n] for j in range(256)], order) for n in range(8)]
        x = [left*cols(M, cs)*inverse for M in matrices]
        y = [sub(M, rs, range(16))*right for M in matrices]
        columns = []
        for j, k in pairs:
            value = -x[j]*y[k]
            if j != k:
                value -= x[k]*y[j]
            columns.append([c for row in value.to_list() for c in row])
        quadratics.append(mk(columns).transpose())
    obstruction = null(L.transpose()).transpose()*quadratics[0].vstack(quadratics[1])
    reduced = obstruction.rref()[0].to_Matrix()
    xs = sp.symbols('x0:8')
    polys = [sp.factor(sum(row[n]*xs[j]*xs[k] for n, (j, k) in enumerate(pairs)))
             for row in reduced.tolist() if any(row)]
    assert polys == [xs[j]*xs[3] for j in [0, 1, 2, 4, 5, 6, 7]]
    B = O.hstack(S)
    rows = piv(B.transpose())
    inverse = sub(B, rows, range(B.shape[1])).inv()

    def coordinates(vector):
        coefficients = inverse*sub(vector, rows, [0])
        assert (B*coefficients-vector).is_zero_matrix
        return [K.to_sympy(row[0]) for row in coefficients.to_list()[O.shape[1]:]]

    a, curve = bell_curve()
    value = mat([[x.subs(a, -sp.I)] for x in curve])
    # The two nullspace normalizations differ by a nonzero scalar.
    assert len(piv(W.hstack(value))) == 1
    assert all(sp.simplify(x.subs(a, -sp.I)+K.to_sympy(w[j])) == 0
               for j, x in enumerate(curve))
    bell_direction = coordinates(mat([[sp.diff(x, a).subs(a, -sp.I)] for x in curve]))
    assert bell_direction == [0, 0, 0, -sp.I, 0, 0, 0, 0]
    parameter = sp.Symbol('lambda')
    R = ore_relations(parameter)
    cs = piv(mat(R.subs(parameter, 0).tolist()))
    others = [j for j in range(16) if j not in cs]
    annihilator = sp.zeros(16, 10)
    solution = -R[:, cs].inv()*R[:, others]
    for j, k in enumerate(cs):
        annihilator[k, :] = solution[j, :]
    for j, k in enumerate(others):
        annihilator[k, j] = 1
    E = top_equations(annihilator.subs(parameter, 0))
    ec = piv(E)
    er = piv(cols(E, ec).transpose())
    right = -top_equations(annihilator.diff(parameter).subs(parameter, 0))*W
    solution = sub(E, er, ec).inv()*sub(right, er, [0])
    derivative = [[K.zero] for _ in words]
    for j, k in enumerate(ec):
        derivative[k] = solution.to_list()[j]
    derivative = mk(derivative)
    assert (E*derivative-right).is_zero_matrix
    ore_direction = coordinates(derivative)
    assert ore_direction == [0, -1, 0, 0, 0, 0, 0, 0]
    return {'affine_tangent_dimension': 67, 'affine_orbit_dimension': 59,
            'normal_weights': weights, 'quadratic_obstructions': list(map(str, polys)),
            'Bell_all_256_coefficients': True,
            'Bell_normal_derivative': list(map(str, bell_direction)),
            'Ore_normal_derivative': list(map(str, ore_direction))}


def verify_nonzero():
    tensor = top(ore_relations(1))
    prime = 97
    residues = []
    for row in tensor.to_list():
        rational = K.to_sympy(row[0])
        assert rational.is_Rational
        residues.append(int(rational.p)*pow(int(rational.q), -1, prime) % prime)
    result = linear_certificate({'prime': prime, 'tensor': residues})
    assert result['affine_tangent_dimension_upper_bound'] == 66
    assert result['affine_orbit_dimension_lower_bound'] == 60
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cn-input')
    args = parser.parse_args()
    result = {'boundary_family': verify_boundary(args.cn_input),
              'K0': verify_local(), 'K1': verify_nonzero()}
    print(json.dumps({'status': 'PASS', 'exact_field': 'Q(i,sqrt(2))', **result}, indent=2))
