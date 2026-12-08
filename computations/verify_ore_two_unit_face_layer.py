#!/usr/bin/env python3
"""Exact transverse certificate for (a^4,1,1,a^-4), a^8 != 1.

The calculation uses coordinate complements, not a standard-dot orthogonal
complement (the latter can degenerate at additional roots of unity).
This verifies finite algebra; geometric Luna/gauge coverage is proved in TeX.
Run after placing under computations/ next to verify_quantum_weight_recursion.py.
"""
import json
from collections import defaultdict
from itertools import permutations, product

import sympy as sp

from verify_quantum_weight_recursion import (
    AXES, WORDS, PAIRS, PIVOT, EXTRA, CutEquations, cut, flatten, dot, weight,
)


def cyclic(word):
    out = {}
    for i in range(4):
        out[word] = out.get(word, 0) + (-1) ** i
        word = word[1:] + word[:1]
    return {w: sp.sympify(v) for w, v in out.items() if v}


def linear_combination(terms):
    out = {}
    for coefficient, tensor in terms:
        for word, value in tensor.items():
            out[word] = out.get(word, 0) + coefficient * value
    return {w: sp.factor(v) for w, v in out.items() if sp.factor(v) != 0}


def background(a):
    a = sp.sympify(a)
    return linear_combination([
        (-1, cyclic((0, 1, 2, 3))),
        (1/a, cyclic((0, 1, 3, 2))),
        (1/a**2, cyclic((0, 2, 1, 3))),
        (-1/a, cyclic((0, 2, 3, 1))),
        (-1, cyclic((0, 3, 1, 2))),
        (1/a**2, cyclic((0, 3, 2, 1))),
    ])


def root_corrections(a):
    """Two root vectors of character e_t-e_u, in the order p,q."""
    a = sp.sympify(a)
    return (
        linear_combination([(-1, cyclic((1, 3, 2, 3)))]),
        linear_combination([(-a**2, cyclic((1, 2, 3, 3))),
                            (-1, cyclic((1, 3, 3, 2)))]),
    )


def correction_tensors(a):
    return (*root_corrections(a),
            linear_combination([(-1, cyclic((0, 0, 0, 3)))]),
            linear_combination([(-sp.Rational(1, 2), cyclic((0, 3, 0, 3)))]),
            linear_combination([(-1, cyclic((0, 3, 3, 3)))]))


def chart_tensor(a, p, q, A, B, C):
    return linear_combination([(1, background(a)),
                              *zip((p, q, A, B, C), correction_tensors(a))])


def unit_on_parameter_open(value, a):
    """Only a and irreducible factors of a^8-1 may occur in a denominator/minor."""
    numerator, denominator = sp.fraction(sp.factor(value))
    assert numerator != 0
    allowed = a * (a**8 - 1)
    for polynomial in (numerator, denominator):
        for factor, _ in sp.factor_list(polynomial, a)[1]:
            assert sp.rem(allowed, factor, a) == 0, factor


def coefficients_regular_on_open(value, a, parameters):
    """Check coefficient denominators without declaring numerators to be units."""
    for coefficient in sp.Poly(sp.expand(value), *parameters).coeffs():
        denominator = sp.fraction(sp.cancel(coefficient))[1]
        for factor, _ in sp.factor_list(denominator, a)[1]:
            assert sp.rem(a * (a**8 - 1), factor, a) == 0, factor


def orbit_columns(base, words):
    columns = []
    for side, i, j in product(AXES, repeat=3):
        col = [base.get(w[:side] + (j,) + w[side+1:], 0)
               if w[side] == i else 0 for w in words]
        if any(col):
            columns.append(sp.Matrix(col))
    matrix = sp.Matrix.hstack(*columns) if columns else sp.zeros(len(words), 0)
    return matrix[:, list(matrix.rref()[1])]


def linear_block(cuts, words, char):
    keys, rows = [], []
    for side, eq in enumerate(cuts):
        for u, v in product(range(10), repeat=2):
            if weight(PAIRS[EXTRA[u]] + PAIRS[EXTRA[v]]) != char:
                continue
            keys.append((side, u, v))
            rows.append([eq.left[u, cut(w, side)[0]] *
                         eq.right[cut(w, side)[1], v] for w in words])
    return keys, sp.Matrix(len(keys), len(words), sum(rows, []))


def maximal_minor(matrix):
    columns = list(matrix.rref()[1])
    if not columns:
        return 0, sp.S.One
    rows = list(matrix[:, columns].T.rref()[1])
    return len(columns), sp.factor(matrix.extract(rows, columns).det())


def tangent_certificate(a):
    base = background(a)
    cuts = [CutEquations(base, side) for side in range(2)]
    groups = defaultdict(list)
    for word in WORDS:
        if any(weight(word)):
            groups[weight(word)].append(word)
    expected = {
        (-1, 0, 0, 1): 2, (1, 0, 0, -1): 2,
        (2, -1, -1, 0): 1, (1, -1, -1, 1): 1,
        (0, -1, -1, 2): 1,
    }
    for char, words in groups.items():
        orbit = orbit_columns(base, words)
        _, linear = linear_block(cuts, words, char)
        ro, mo = maximal_minor(orbit)
        rl, ml = maximal_minor(linear)
        assert linear * orbit == sp.zeros(linear.rows, orbit.cols)
        unit_on_parameter_open(mo, a)
        unit_on_parameter_open(ml, a)
        assert len(words) - ro - rl == expected.get(char, 0)
    assert len(groups) == 34
    return expected


def common_lie(tensor, i, j):
    out = {}
    for word, value in tensor.items():
        for side in range(4):
            if word[side] == j:
                target = word[:side] + (i,) + word[side+1:]
                out[target] = out.get(target, 0) + value
    return {w: sp.factor(v) for w, v in out.items() if sp.factor(v) != 0}


def module_certificate(a):
    base = background(a)
    roots = root_corrections(a)
    for root in roots:
        assert not common_lie(root, 3, 0)
        result = root
        for _ in range(3):
            result = common_lie(result, 0, 3)
        assert not result
    minors = []
    for char, steps in [((-1, 0, 0, 1), 0), ((0, 0, 0, 0), 1),
                        ((1, 0, 0, -1), 2)]:
        words = [w for w in WORDS if weight(w) == char]
        columns = []
        for root in roots:
            for _ in range(steps):
                root = common_lie(root, 0, 3)
            columns.append(sp.Matrix([root.get(w, 0) for w in words]))
        extension = orbit_columns(base, words).row_join(sp.Matrix.hstack(*columns))
        rows = list(extension.T.rref()[1])
        assert len(rows) == extension.cols
        minor = sp.factor(extension[rows, :].det())
        unit_on_parameter_open(minor, a)
        minors.append(str(minor))
    # The f triplet is another SL2 module, disjoint by its central character.
    f = correction_tensors(a)[2:]
    for i, j in ((0, 3), (3, 0)):
        matrix = sp.Matrix.hstack(*(sp.Matrix([v.get(w, 0) for w in WORDS]) for v in f))
        for vector in f:
            transformed = common_lie(vector, i, j)
            rhs = sp.Matrix([transformed.get(w, 0) for w in WORDS])
            assert matrix.row_join(rhs).rank() == 3
    return minors


def reconstruction_certificate(a):
    base = background(a)
    cuts = [CutEquations(base, side) for side in range(2)]
    lam = (0, -1, -1, 2)
    groups = defaultdict(list)
    for word in WORDS:
        if dot(weight(word), lam) > 0:
            groups[weight(word)].append(word)
    tensors = correction_tensors(a)
    parameters = sp.symbols('p q A B C')
    tensor, equations = dict(base), []
    for char, words in sorted(groups.items(), key=lambda item: (dot(item[0], lam), item[0])):
        orbit = orbit_columns(base, words)
        keys, linear = linear_block(cuts, words, char)
        indices = list(linear.rref()[1])
        dspace = sp.eye(len(words))[:, indices]
        ld = linear[:, indices]
        ki = [i for i, v in enumerate(tensors) if weight(next(iter(v))) == char]
        kspace = sp.Matrix.hstack(*(sp.Matrix([tensors[i].get(w, 0) for w in words])
                                   for i in ki)) if ki else sp.zeros(len(words), 0)
        frame = orbit.row_join(kspace).row_join(dspace)
        assert frame.rows == frame.cols
        unit_on_parameter_open(frame.det(), a)
        kval = kspace * sp.Matrix([parameters[i] for i in ki]) if ki else sp.zeros(len(words), 1)
        residual = [eq.residual(tensor) for eq in cuts]
        rhs = -sp.Matrix(len(keys), 1, [sp.factor(residual[side][u, v]) for side, u, v in keys])
        rows = list(ld.T.rref()[1])
        unit_on_parameter_open(ld[rows, :].det(), a)
        solution = ld[rows, :].inv() * rhs[rows, :]
        equations.extend(sp.factor(v) for v in ld*solution-rhs if sp.factor(v) != 0)
        block = kval + dspace * solution
        tensor.update({w: sp.factor(v) for w, v in zip(words, block) if sp.factor(v) != 0})
    p, q, A, B, C = parameters
    # Certify the ideal over the localized coefficient ring, not just QQ(a).
    # These three triangular residuals generate (qA,qB,qC) using no division:
    # qB=a^2*q*(qA)-g2 and qC=g3-a^2*q*(qB).
    generators = [q*A, q*(a**2*q*A-B), q*(a**2*q*B+C)]
    for generator in generators:
        witnesses = []
        for equation in equations:
            quotient = sp.cancel(equation / generator)
            if quotient != 0 and not set(parameters).intersection(quotient.free_symbols):
                unit_on_parameter_open(quotient, a)
                witnesses.append(quotient)
        assert witnesses, generator
    ideal = sp.groebner([q*A, q*B, q*C], *parameters, domain=sp.QQ.frac_field(a))
    # Reduction here uses the fixed monomial generators with leading coefficient 1.
    # Every input has coefficients regular on the specified parameter open.
    for equation in equations:
        coefficients_regular_on_open(equation, a, parameters)
        assert ideal.reduce(sp.expand(equation))[1] == 0
    for value in tensor.values():
        coefficients_regular_on_open(value, a, parameters)
    linear_tensor = chart_tensor(a, *parameters)
    for word in WORDS:
        assert ideal.reduce(sp.expand(tensor.get(word, 0)-linear_tensor.get(word, 0)))[1] == 0
    # Directly check every rank equation on the linear accepted model.
    for eq in cuts:
        for value in eq.residual(linear_tensor):
            assert ideal.reduce(sp.expand(value))[1] == 0
    return [str(v) for v in ideal]


def relation_certificate(a):
    p, q, A, B, C = sp.symbols('p q A B C')
    matrix = flatten(chart_tensor(a, p, q, A, B, C), 0)
    leading = [(3, 0), (1, 0), (1, 3), (2, 0), (2, 3), (2, 1)]
    rows = [4*i+j for i, j in leading]
    minor = matrix.extract(rows, PIVOT)
    unit_on_parameter_open(minor.det(), a)
    relations = matrix[:, PIVOT] * minor.inv()
    expected = [
        {(0, 3): 1, (3, 3): a**2*q},
        {(0, 1): a, (3, 1): a**2*(p-a*q)},
        {(3, 1): a},
        {(0, 2): 1/a, (3, 2): -p-a*q},
        {(3, 2): 1/a},
        {(1, 2): a**2, (0, 0): a**2*A, (0, 3): a**2*B, (3, 3): a**2*C},
    ]
    for j, rhs in enumerate(expected):
        for i, pair in enumerate(PAIRS):
            target = int(i == rows[j]) - rhs.get(pair, 0)
            assert sp.factor(relations[i, j]-target) == 0


def main():
    a = sp.Symbol('a', nonzero=True)
    tangent = tangent_certificate(a)
    modules = module_certificate(a)
    ideal = reconstruction_certificate(a)
    relation_certificate(a)
    print(json.dumps({
        'status': 'PASS',
        'parameter_open': 'a != 0 and a^8 != 1',
        'nonzero_character_count': 34,
        'transverse_nonzero_weights': [{'weight': w, 'dimension': d} for w, d in tangent.items()],
        'adjoint_module_orbit_extension_minors': modules,
        'accepted_chart_ideal': ideal,
        'uniform_ideal_certificate': 'three triangular residual generators up units; all residuals and forced coefficients regular over Q[a,1/(a(a^8-1))]',
        'accepted_tensor': 'linear w+pR+qS+A F0+B F1+C F2; all forced terms vanish modulo q(A,B,C)',
        'relations_checked': 6,
        'scope': 'Exact finite tangent, SL2-module, Schur-recursion, and relation certificate; geometric coverage and component membership use the paper proofs.'
    }, separators=(',', ':')))


if __name__ == '__main__':
    main()
