#!/usr/bin/env python3
"""Exact two-chart certificate over Q[a]/(a^4+1).

All rank choices and inverses are made in this algebraic number field, not by
specializing a generic-a echelon form.  Reconstructed tensors are generated on
request and are not stored as a word-list artifact.  The geometric coverage
argument and conversion to an H-invariant slice belong in the paper.
"""
import json
from collections import defaultdict
from itertools import permutations, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_ore_two_unit_face_layer import (
    AXES, WORDS, PAIRS, PIVOT, EXTRA, weight, dot, cut, flatten,
    background, correction_tensors, common_lie,
)
from verify_quantum_weight_recursion import CHAMBERS

A_ROOT = sp.Symbol('a')
_FIELD_VARIABLE = sp.Symbol('_field_variable')
FIELD = sp.QQ.alg_field_from_poly(sp.Poly(_FIELD_VARIABLE**4+1, _FIELD_VARIABLE), alias='a')
GENERATOR = FIELD.unit
MODULUS = sp.Poly(A_ROOT**4+1, A_ROOT)
PARAMETERS = sp.symbols('p q A B C X Y Z')
WEIGHTS = [(-1, 0, 0, 1), (1, 0, 0, -1),
           (2, -1, -1, 0), (1, -1, -1, 1), (0, -1, -1, 2),
           (-1, 2, 0, -1), (-1, 1, 1, -1), (-1, 0, 2, -1)]
WEIGHT_NAMES = ['r+', 'r-', 'F0', 'F1', 'F2', 'Gx', 'Gmid', 'Gy']
CHARTS = {'A': (0, 1, -2, 1), 'B': (0, 2, 2, 3)}


def field_scalar(expression):
    numerator, denominator = sp.fraction(sp.cancel(expression))
    def evaluate(polynomial):
        result = FIELD.zero
        for coefficient in sp.Poly(polynomial, A_ROOT).all_coeffs():
            result = result*GENERATOR + FIELD.from_sympy(coefficient)
        return result
    return evaluate(numerator) / evaluate(denominator)


def field_expression(value):
    result = sp.S.Zero
    for coefficient in value.to_list():
        result = result*A_ROOT + FIELD.dom.to_sympy(coefficient)
    return sp.expand(result)


def exact_matrix(matrix):
    return DomainMatrix([[field_scalar(v) for v in matrix.row(i)]
                         for i in range(matrix.rows)], matrix.shape, FIELD)


def expression_matrix(matrix):
    return sp.Matrix(matrix.shape[0], matrix.shape[1],
                     [field_expression(v) for row in matrix.to_list() for v in row])


def coefficient_reduce(expression):
    return sp.Poly(sp.expand(expression), A_ROOT).rem(MODULUS).as_expr()


def reduce_matrix(matrix):
    return matrix.applyfunc(coefficient_reduce)


def resonant_background():
    return {w: field_expression(field_scalar(v)) for w, v in background(A_ROOT).items()}


def resonant_corrections():
    a = A_ROOT
    old = list(correction_tensors(a))
    extra = [
        {(1, 1, 1, 2): a**2, (1, 1, 2, 1): -1,
         (1, 2, 1, 1): -a**2, (2, 1, 1, 1): 1},
        {(1, 2, 1, 2): a**2, (2, 1, 2, 1): a**2},
        {(1, 2, 2, 2): a**2, (2, 1, 2, 2): -1,
         (2, 2, 1, 2): -a**2, (2, 2, 2, 1): 1},
    ]
    return [{w: field_expression(field_scalar(c)) for w, c in v.items()} for v in old+extra]


def orbit_columns(base, words):
    columns = []
    for side, i, j in product(AXES, repeat=3):
        column = [base.get(w[:side]+(j,)+w[side+1:], 0) if w[side] == i else 0
                  for w in words]
        if any(column):
            columns.append(sp.Matrix(column))
    raw = sp.Matrix.hstack(*columns) if columns else sp.zeros(len(words), 0)
    matrix = exact_matrix(raw)
    _, pivots = matrix.rref()
    return matrix.extract(list(range(len(words))), list(pivots))


class ExactCut:
    def __init__(self, base, side):
        self.side = side
        self.base = flatten(base, side)
        self.core = self.base.extract(PIVOT, PIVOT)
        self.inverse = expression_matrix(exact_matrix(self.core).inv())
        selector = sp.eye(16)
        self.left = reduce_matrix(selector[EXTRA, :] -
                                  self.base.extract(EXTRA, PIVOT)*self.inverse*selector[PIVOT, :])
        self.right = reduce_matrix(selector[:, EXTRA] -
                                   selector[:, PIVOT]*self.inverse*self.base.extract(PIVOT, EXTRA))

    def residual(self, tensor):
        matrix = flatten(tensor, self.side)
        core = matrix.extract(PIVOT, PIVOT)
        nilpotent = reduce_matrix(self.inverse*(core-self.core))
        power, total = sp.eye(6), sp.eye(6)
        for _ in range(1, 6):
            power = reduce_matrix(power*(-nilpotent))
            total += power
        assert reduce_matrix(power*nilpotent).is_zero_matrix
        inverse = reduce_matrix(total*self.inverse)
        return reduce_matrix(matrix.extract(EXTRA, EXTRA) -
                             matrix.extract(EXTRA, PIVOT)*inverse*matrix.extract(PIVOT, EXTRA))


def linear_block(cuts, words, char):
    keys, rows = [], []
    for side, equation in enumerate(cuts):
        for u, v in product(range(10), repeat=2):
            if weight(PAIRS[EXTRA[u]]+PAIRS[EXTRA[v]]) != char:
                continue
            keys.append((side, u, v))
            rows.append([equation.left[u, cut(w, side)[0]] *
                         equation.right[cut(w, side)[1], v] for w in words])
    return keys, exact_matrix(sp.Matrix(len(keys), len(words), sum(rows, [])))


def tangent_certificate():
    base = resonant_background()
    cuts = [ExactCut(base, side) for side in range(2)]
    groups = defaultdict(list)
    for word in WORDS:
        groups[weight(word)].append(word)
    expected = dict(zip(WEIGHTS, [2, 2, 1, 1, 1, 1, 1, 1]))
    orbit_dimension = tangent_dimension = 0
    for char, words in groups.items():
        orbit = orbit_columns(base, words)
        _, linear = linear_block(cuts, words, char)
        _, pivots = linear.rref()
        ro, rl = orbit.shape[1], len(pivots)
        assert (linear*orbit).is_zero_matrix
        dimension = len(words)-ro-rl
        assert dimension == (3 if not any(char) else expected.get(char, 0))
        orbit_dimension += ro
        tangent_dimension += len(words)-rl
    assert (orbit_dimension, tangent_dimension) == (56, 69)
    return {'affine_orbit': 56, 'projective_stabilizer_dimension': 5,
            'affine_tangent': 69, 'transverse_tangent': 13,
            'nonzero_weights': [{'weight': w, 'dimension': d} for w, d in expected.items()]}


def module_certificate():
    base = resonant_background()
    corrections = resonant_corrections()
    for root in corrections[:2]:
        assert not common_lie(root, 3, 0)
    for char, steps in [(WEIGHTS[0], 0), ((0, 0, 0, 0), 1), (WEIGHTS[1], 2)]:
        words = [w for w in WORDS if weight(w) == char]
        vectors = []
        for root in corrections[:2]:
            for _ in range(steps):
                root = common_lie(root, 0, 3)
            vectors.append(sp.Matrix([root.get(w, 0) for w in words]))
        orbit = orbit_columns(base, words)
        extended = orbit.hstack(exact_matrix(sp.Matrix.hstack(*vectors)))
        assert len(extended.rref()[1]) == orbit.shape[1]+2
    fmatrix = exact_matrix(sp.Matrix.hstack(*(sp.Matrix([v.get(w, 0) for w in WORDS])
                                              for v in corrections[2:5])))
    for i, j in ((0, 3), (3, 0)):
        for vector in corrections[2:5]:
            image = common_lie(vector, i, j)
            column = exact_matrix(sp.Matrix([image.get(w, 0) for w in WORDS]))
            assert len(fmatrix.hstack(column).rref()[1]) == 3
        assert all(not common_lie(vector, i, j) for vector in corrections[5:])
    # Actual tensor action rho sends each word to its left cyclic rotation.
    eigenvalues = [-A_ROOT**2, sp.S.One, A_ROOT**2]
    for vector, eigenvalue in zip(corrections[5:], eigenvalues):
        rotated = {w[1:]+w[:1]: c for w, c in vector.items()}
        assert all(coefficient_reduce(rotated.get(w, 0)-eigenvalue*vector.get(w, 0)) == 0
                   for w in WORDS)
    return {'raw_left_rotation_on_G': list(map(str, eigenvalues)),
            'module_structure': 'two adjoint U modules, Sym2(U) with outer character, three SL2(U)-trivial characters'}


def finite_swap(tensor):
    """Position-dependent involution: x_i -> a^(-2i)y_i, y_i -> a^(2i)x_i."""
    result = {}
    for word, coefficient in tensor.items():
        target = list(word)
        for side, letter in enumerate(word):
            if letter == 1:
                target[side] = 2
                coefficient *= A_ROOT**(-2*side)
            elif letter == 2:
                target[side] = 1
                coefficient *= A_ROOT**(2*side)
        result[tuple(target)] = field_expression(field_scalar(coefficient))
    return result


def finite_action_certificate():
    base, corrections = resonant_background(), resonant_corrections()
    transformed = finite_swap(base)
    assert all(field_scalar(transformed.get(w, 0)-base.get(w, 0)) == FIELD.zero for w in WORDS)
    targets = [(0, -1), (1, 1), (2, 1), (3, 1), (4, 1),
               (7, A_ROOT**2), (6, -1), (5, -A_ROOT**2)]
    for tensor, (index, coefficient) in zip(corrections, targets):
        transformed = finite_swap(tensor)
        assert all(field_scalar(transformed.get(w, 0)-coefficient*corrections[index].get(w, 0)) == FIELD.zero
                   for w in WORDS)
        doubled = finite_swap(transformed)
        assert all(field_scalar(doubled.get(w, 0)-tensor.get(w, 0)) == FIELD.zero for w in WORDS)
    # Descendants complete the two adjoint modules; s commutes with GL(U).
    for tensor, sign in zip(corrections[:2], [-1, 1]):
        for _ in range(2):
            tensor = common_lie(tensor, 0, 3)
            transformed = finite_swap(tensor)
            assert all(field_scalar(transformed.get(w, 0)-sign*tensor.get(w, 0)) == FIELD.zero
                       for w in WORDS)
    return ['R->-R', 'S->S', 'F_j->F_j', 'Gx->a^2 Gy',
            'Gmid->-Gmid', 'Gy->-a^2 Gx']


def tangent_period_two_certificate():
    """Check rho^2=h on every tangent quotient, including all three zero modes."""
    base = resonant_background()
    cuts = [ExactCut(base, side) for side in range(2)]
    groups = defaultdict(list)
    for word in WORDS:
        groups[weight(word)].append(word)
    checked = 0
    for char, words in groups.items():
        orbit = orbit_columns(base, words)
        _, linear = linear_block(cuts, words, char)
        kernel = linear.nullspace().transpose()
        permutation = [[FIELD.zero for _ in words] for _ in words]
        for column, word in enumerate(words):
            permutation[words.index(word[2:]+word[:2])][column] = FIELD.one
        rho_squared = DomainMatrix(permutation, (len(words), len(words)), FIELD)
        # h fixes U and sends x to a^2 x and y to -a^2 y. Its base character is 1.
        h_scalar = GENERATOR**(2*words[0].count(1)) * (-GENERATOR**2)**words[0].count(2)
        difference = rho_squared*kernel-kernel.scalarmul(h_scalar)
        assert len(orbit.hstack(difference).rref()[1]) == orbit.shape[1]
        checked += 1
    assert checked == 35
    return {'weight_blocks_checked': checked, 'zero_weight_modes_checked': 3,
            'identity': 'rho^2=h on the full transverse tangent; h|U=1,h(x)=a^2*x,h(y)=-a^2*y',
            'scope': 'Tangent identity only; the finite-order formal and attraction argument is in the paper.'}


def support_certificate():
    supports = {frozenset(i for i, w in enumerate(WEIGHTS) if dot(w, lam) > 0)
                for chamber in CHAMBERS for lam in permutations(chamber)}
    maximal = {s for s in supports if not any(s < t for t in supports)}
    group = [(0, 1, 2, 3), (3, 1, 2, 0), (0, 2, 1, 3), (3, 2, 1, 0)]
    def orbit(support):
        return {frozenset(WEIGHTS.index(tuple(WEIGHTS[i][j] for j in p)) for i in support)
                for p in group}
    representatives = {min(tuple(sorted(t)) for t in orbit(s)) for s in maximal}
    assert len(maximal) == 6
    assert representatives == {(0, 2, 3, 4, 5), (0, 4, 5, 6, 7)}
    for name, target in [('A', {0, 2, 3, 4, 5}), ('B', {0, 4, 5, 6, 7})]:
        assert {i for i, w in enumerate(WEIGHTS) if dot(w, CHARTS[name]) > 0} == target
    return {'maximal_positive_supports': 6, 'orbits': 2,
            'representatives': [[WEIGHT_NAMES[i] for i in r] for r in sorted(representatives)]}


def normal_form(expression, chart):
    """Explicit quotient reductions; no generic coefficient-field Groebner step."""
    p, q, A, B, C, X, Y, Z = PARAMETERS
    result = 0
    for powers, coefficient in sp.Poly(coefficient_reduce(expression), *PARAMETERS).terms():
        pp, qq, aa, bb, cc, xx, yy, zz = powers
        if chart == 'A' and qq and (aa or bb or cc):
            continue
        if chart == 'B' and qq and cc:
            coefficient /= 2**qq
            cc += qq
            yy += qq
            qq = 0
        result += coefficient*p**pp*q**qq*A**aa*B**bb*C**cc*X**xx*Y**yy*Z**zz
    return sp.expand(result)


def reconstruct(chart):
    """Return sparse accepted tensor and finite equation witnesses for chart A/B."""
    base = resonant_background()
    cuts = [ExactCut(base, side) for side in range(2)]
    lam, corrections = CHARTS[chart], resonant_corrections()
    groups = defaultdict(list)
    for word in WORDS:
        if dot(weight(word), lam) > 0:
            groups[weight(word)].append(word)
    tensor, equations, free_indices = dict(base), [], []
    for char, words in sorted(groups.items(), key=lambda item: (dot(item[0], lam), item[0])):
        orbit = orbit_columns(base, words)
        keys, linear = linear_block(cuts, words, char)
        _, pivots = linear.rref()
        dspace = sp.eye(len(words))[:, list(pivots)]
        ld = linear.extract(list(range(linear.shape[0])), list(pivots))
        _, rows = ld.transpose().rref()
        inverse = expression_matrix(ld.extract(list(rows), list(range(ld.shape[1]))).inv())
        indices = [i for i, v in enumerate(corrections) if weight(next(iter(v))) == char]
        kspace = sp.Matrix.hstack(*(sp.Matrix([corrections[i].get(w, 0) for w in words])
                                   for i in indices)) if indices else sp.zeros(len(words), 0)
        frame = orbit.hstack(exact_matrix(kspace)).hstack(exact_matrix(dspace))
        assert frame.shape[0] == frame.shape[1] and frame.det() != FIELD.zero
        kval = kspace*sp.Matrix([PARAMETERS[i] for i in indices]) if indices else sp.zeros(len(words), 1)
        free_indices.extend(indices)
        residual = [cut_equation.residual(tensor) for cut_equation in cuts]
        rhs = -sp.Matrix(len(keys), 1, [residual[side][u, v] for side, u, v in keys])
        solution = reduce_matrix(inverse*rhs[list(rows), :])
        remainder = reduce_matrix(expression_matrix(ld)*solution-rhs)
        equations.extend(sp.factor(e) for e in remainder if e != 0)
        values = reduce_matrix(kval+dspace*solution)
        tensor.update({w: v for w, v in zip(words, values) if v != 0})
    a = A_ROOT
    p, q, A, B, C, X, Y, Z = PARAMETERS
    if chart == 'A':
        witnesses = [-4*a**2*A*q, -4*q*(A*q+B*a**2), 4*q*(B*q-C*a**2)]
        ideal_description = ['q*A', 'q*B', 'q*C']
        assert set(free_indices) == {0, 1, 2, 3, 4, 5}
    else:
        witnesses = [-2*a**2*C*(2*q-C*Y)]
        ideal_description = ['C*(2*q-C*Y)']
        assert set(free_indices) == {0, 1, 4, 5, 6, 7}
    # These exact witnesses generate the displayed ideals over FIELD.
    for witness in witnesses:
        assert any(coefficient_reduce(equation-witness) == 0 for equation in equations)
    assert all(normal_form(equation, chart) == 0 for equation in equations)
    accepted = {w: normal_form(v, chart) for w, v in tensor.items()}
    accepted = {w: v for w, v in accepted.items() if v != 0}
    # Recheck the full nonlinear equations on the quotient representative.
    for equation in cuts:
        assert all(normal_form(value, chart) == 0 for value in equation.residual(accepted))
    max_degree = max(sp.Poly(v, *PARAMETERS).total_degree() for v in accepted.values())
    return accepted, {'chart': chart, 'cocharacter': lam,
                      'free_parameters': [str(PARAMETERS[i]) for i in sorted(free_indices)],
                      'ideal': ideal_description, 'exact_residual_witnesses': list(map(str, witnesses)),
                      'nonzero_tensor_words': len(accepted), 'max_parameter_degree': max_degree,
                      'forced_corrections': 'nonzero in general; sparse tensor regenerated by reconstruct(chart)'}


def compact_formula(chart):
    """Short tensor formulas printed in the paper; independently compare to recursion."""
    a = A_ROOT
    i = a**2
    p, q, A, B, C, X, Y, Z = PARAMETERS
    H0 = {(0, 0, 1, 1): -i, (0, 1, 1, 0): 1,
          (1, 0, 0, 1): -1, (1, 1, 0, 0): i}
    H1 = {(0, 1, 1, 3): 1, (0, 3, 1, 1): -i,
          (1, 0, 3, 1): -1, (1, 1, 3, 0): i}
    H2 = {(1, 1, 3, 3): i, (1, 3, 3, 1): -1,
          (3, 1, 1, 3): 1, (3, 3, 1, 1): -i}
    K = {(1, 0, 3, 1): -a, (1, 1, 0, 3): a**3,
         (1, 1, 3, 0): -a**3, (1, 3, 0, 1): a}
    L = {(1, 2, 3, 3): 2*i, (1, 3, 2, 3): -2*a,
         (1, 3, 3, 2): 1, (2, 1, 3, 3): -1,
         (3, 1, 2, 3): i, (3, 3, 1, 2): i}
    Ly = {(2, 2, 3, 3): -i, (2, 3, 3, 2): -1,
          (3, 2, 2, 3): 1, (3, 3, 2, 2): i}
    corrections = resonant_corrections()
    if chart == 'A':
        terms = list(zip((p, q, A, B, C, X), corrections[:6]))
        terms += [(A*X, H0), (B*X, H1), (C*X, H2), (A*p*X, K),
                  (i*B*p*X, {(3, 1, 3, 1): 1}),
                  (a*A*p**2*X, {(1, 3, 1, 3): 1}),
                  (-a*A*p*X**2, {(1, 1, 1, 1): 1})]
    else:
        terms = [(PARAMETERS[j], corrections[j]) for j in (0, 1, 4, 5, 6, 7)]
        terms += [(C*X, H2), (C*Y, L), (C*Z, Ly),
                  (i*C**2*Y, {(3, 3, 3, 3): 1})]
    tensor = dict(resonant_background())
    for coefficient, vector in terms:
        for word, value in vector.items():
            tensor[word] = tensor.get(word, 0)+coefficient*value
    return {w: normal_form(value, chart) for w, value in tensor.items()
            if normal_form(value, chart) != 0}


def compact_formula_certificate(chart, reconstructed):
    compact = compact_formula(chart)
    assert all(normal_form(compact.get(w, 0)-reconstructed.get(w, 0), chart) == 0 for w in WORDS)
    return 'all 256 tensor coefficients agree with the printed compact formula over the chart quotient'


def main():
    tangent = tangent_certificate()
    module = module_certificate()
    finite_action = finite_action_certificate()
    tangent_period = tangent_period_two_certificate()
    support = support_certificate()
    charts = []
    for name in ('A', 'B'):
        tensor, summary = reconstruct(name)
        summary['compact_formula_check'] = compact_formula_certificate(name, tensor)
        charts.append(summary)
    print(json.dumps({'status': 'PASS', 'coefficient_field': 'Q[a]/(a^4+1)',
                      **tangent, **module, **support, 'finite_swap': finite_action,
                      'period_two_tangent_check': tangent_period, 'charts': charts,
                      'scope': 'Exact finite transverse ranks, modules, positive supports and full Schur charts. Geometric coverage, component membership, orbit classification and periods require the paper arguments.'},
                     separators=(',', ':')))


if __name__ == '__main__':
    main()
