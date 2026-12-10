#!/usr/bin/env python3
"""Exact adjacent relation symmetrizers; contains no external coefficient table.

Default: verify the linear map on full symmetric and alternating relation
spaces. With --input PATH: read a JSON object with `relations` (rows of 16
coefficients), optional `symbols`, and `minor_rows` (16 zero-based indices).
An optional `expected_determinant` is checked exactly. Coefficients are exact
expressions over Q(i) in the listed symbols. Relation/word order is fixed by
the input; pair order is lexicographic. Source adapters stay outside this repo.

--twist PATH instead checks an invertible `automorphism` on `relations`,
using `minor_columns` as an exact row-space chart, and its ordinary right
twist R(1 tensor G^-1)^t. By default the result must be symmetric; optional
`target_relations` and `target_minor_columns` request exact row-space equality
with a specified target. Printed determinants specify all chart restrictions.
Optional `central_index`, `quotient_rows` and `quotient_columns` additionally
certify a central generator and a rank-three symmetric ternary quotient.
This linear certificate does not by itself prove that the central element
is regular or that the quotient is AS regular.

Optional cyclotomic_order and root_symbol in --twist input select exact
Q(zeta_n)(symbols). In that mode all row charts are chosen canonically and
checked to be units in the Laurent ring specified by unit_parameters;
target_relations is required. This certifies the whole stated parameter
domain, not only the function field. No external coefficient table is used.
Optional common_basis applies a common generator basis after the right
twist; its determinant is also checked to be a Laurent unit.

--gauge PATH checks four invertible generator_changes, repeated with period4,
against a constant target_relations space. These need not be automorphisms.
The exact row charts and all input denominators must be units in the ring
localized at unit_polynomials. This certifies an indexed isomorphism over
that entire domain, including all special values allowed by those units.
Optional extensions selects an exact algebraic number field for --gauge;
the default remains Q(i).
"""
import argparse
import json
from itertools import combinations, combinations_with_replacement
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix


PAIRS = list(combinations(range(4), 2))


def symmetry_matrix(relations):
    """F_R(H) = alternating part of (1 tensor H)R, H row-major."""
    assert relations.cols == 16
    matrix = sp.zeros(6 * relations.rows, 16)
    for n in range(relations.rows):
        for p, (i, j) in enumerate(PAIRS):
            for k in range(4):
                matrix[6*n+p, 4*j+k] += relations[n, 4*i+k]
                matrix[6*n+p, 4*i+k] -= relations[n, 4*j+k]
    return matrix.applyfunc(sp.expand)


def rank(matrix, symbols=()):
    domain = sp.QQ_I.frac_field(*symbols) if symbols else sp.QQ_I
    return DomainMatrix.from_Matrix(matrix).convert_to(domain).rank()


def self_check():
    symmetric = sp.zeros(10, 16)
    for n, (i, j) in enumerate(combinations_with_replacement(range(4), 2)):
        symmetric[n, 4*i+j] = 1
        symmetric[n, 4*j+i] = 1
    alternating = sp.zeros(6, 16)
    for n, (i, j) in enumerate(PAIRS):
        alternating[n, 4*i+j] = 1
        alternating[n, 4*j+i] = -1
    fs, fa = symmetry_matrix(symmetric), symmetry_matrix(alternating)
    assert rank(fs) == 15 and rank(fa) == 16
    assert fs * sp.Matrix(list(sp.eye(4))) == sp.zeros(60, 1)
    # Independent bases preserve existence of an invertible symmetrizer.
    left = sp.Matrix([[1, 1, 0, 0], [0, 1, 0, 0],
                      [0, 0, 1, 1], [0, 0, 0, 1]])
    right = sp.diag(1, 2, 3, 5)
    moved = symmetric * sp.kronecker_product(left, right).T
    # Applying H after right makes the two changes equal.
    h = left * right.inv()
    fm = symmetry_matrix(moved)
    assert fm * sp.Matrix(list(h)) == sp.zeros(60, 1)
    assert rank(fm) == 15
    return {"full_symmetric_rank": 15, "full_alternating_rank": 16,
            "independent_basis_identity": "PASS"}


def certificate(path):
    data = json.loads(Path(path).read_text())
    symbols = tuple(sp.Symbol(name) for name in data.get("symbols", []))
    local = {str(x): x for x in symbols} | {"I": sp.I}
    parse = lambda x: sp.cancel(sp.sympify(x, locals=local))
    relations = sp.Matrix([[parse(x) for x in row] for row in data["relations"]])
    assert all(x.free_symbols <= set(symbols) and not x.has(sp.Float) for x in relations)
    matrix = symmetry_matrix(relations)
    indices = data["minor_rows"]
    assert len(indices) == len(set(indices)) == 16
    minor = matrix[indices, :]
    domain = sp.QQ_I.frac_field(*symbols) if symbols else sp.QQ_I
    determinant = domain.to_sympy(DomainMatrix.from_Matrix(minor).convert_to(domain).det())
    assert determinant != 0
    if "expected_determinant" in data:
        assert sp.cancel(determinant - parse(data["expected_determinant"])) == 0
    return {"shape": list(matrix.shape), "minor_rows": indices,
            "determinant": str(sp.factor(determinant)),
            "rank": 16, "kernel_dimension": 0,
            "scope": "Exact minor; special points require its numerator nonzero and coefficients defined."}


def twist_certificate(path):
    data = json.loads(Path(path).read_text())
    if 'cyclotomic_order' in data:
        return cyclotomic_twist_certificate(data)
    symbols = tuple(sp.Symbol(name) for name in data.get('symbols', []))
    local = {str(x): x for x in symbols} | {'I': sp.I}
    parse = lambda x: sp.cancel(sp.sympify(x, locals=local))
    matrix = lambda rows: sp.Matrix([[parse(x) for x in row] for row in rows])
    relations, change = matrix(data['relations']), matrix(data['automorphism'])
    assert relations.cols == 16 and change.shape == (4, 4)
    assert all(x.free_symbols <= set(symbols) and not x.has(sp.Float)
               for x in list(relations)+list(change))
    determinants = []
    def contains(source, target, columns):
        minor = target[:, columns]
        det = sp.factor(minor.det())
        assert det != 0
        determinants.append(str(det))
        error = source - source[:, columns]*minor.inv()*target
        assert all(sp.cancel(v) == 0 for v in error)
    det = sp.factor(change.det())
    assert det != 0
    contains(relations*sp.kronecker_product(change, change).T,
             relations, data['minor_columns'])
    moved = relations*sp.kronecker_product(sp.eye(4), change.inv()).T
    if 'target_relations' in data:
        target = matrix(data['target_relations'])
        contains(moved, target, data['target_minor_columns'])
        contains(target, moved, data['moved_minor_columns'])
        conclusion = 'Exact target relation space'
    elif 'central_index' not in data:
        assert all(sp.cancel(v) == 0 for v in symmetry_matrix(moved)*sp.Matrix(list(sp.eye(4))))
        conclusion = 'All relations symmetric'
    else:
        conclusion = 'Central generator and symmetric ternary quotient'
    if 'central_index' in data:
        t=data['central_index']
        assert t in range(4)
        others=[j for j in range(4) if j!=t]
        central=sp.zeros(3,16)
        for n,j in enumerate(others):
            central[n,4*t+j]=1
            central[n,4*j+t]=-1
        contains(central,moved,data['moved_minor_columns'])
        quotient=moved[:,[4*i+j for i in others for j in others]]
        basis=quotient[data['quotient_rows'],:]
        assert basis.rows==3 and len(data['quotient_columns'])==3
        contains(quotient,basis,data['quotient_columns'])
        assert all(sp.cancel(v)==0 for v in
                   quotient-quotient[:,[3*j+i for i in range(3) for j in range(3)]])
        conclusion+='; central generator and rank-three symmetric quotient certified'
    return {'automorphism_determinant': str(det), 'row_chart_determinants': determinants,
            'conclusion': conclusion, 'coefficient_field': 'Q(i) in the listed symbols'}


def cyclotomic_twist_certificate(data):
    order = data['cyclotomic_order']
    assert isinstance(order, int) and order >= 3
    X = sp.Symbol('_cyclotomic_X')
    root = sp.CRootOf(sp.cyclotomic_poly(order, X), 0)
    base = sp.QQ.algebraic_field(root)
    symbols = tuple(sp.Symbol(name) for name in data.get('symbols', []))
    domain = base.frac_field(*symbols) if symbols else base
    names = {str(x): x for x in symbols} | {data['root_symbol']: root}
    units = set(data.get('unit_parameters', []))
    assert units <= {str(x) for x in symbols}
    def monomial_unit(poly):
        terms = poly.terms()
        return len(terms) == 1 and all(
            exponent == 0 or str(symbols[j]) in units
            for j, exponent in enumerate(terms[0][0]))
    def is_unit(value):
        if not value:
            return False
        return (not symbols or
                (monomial_unit(value.numer) and monomial_unit(value.denom)))
    def matrix(rows):
        result = []
        for row in rows:
            values = []
            for item in row:
                expression = sp.sympify(item, locals=names)
                assert not expression.has(sp.Float)
                value = domain.from_sympy(expression)
                assert not symbols or monomial_unit(value.denom)
                values.append(value)
            result.append(values)
        return DomainMatrix(result, (len(result), len(result[0])), domain)
    R = matrix(data['relations'])
    H = matrix(data['automorphism'])
    T = matrix(data['target_relations'])
    assert R.shape == T.shape == (6, 16) and H.shape == (4, 4)
    assert is_unit(H.det())
    def kron(A, B):
        aa, bb = A.to_list(), B.to_list()
        result = [
            [aa[i][j]*bb[k][l] for j in range(A.shape[1])
             for l in range(B.shape[1])]
            for i in range(A.shape[0]) for k in range(B.shape[0])]
        return DomainMatrix(result, (A.shape[0]*B.shape[0],
                                     A.shape[1]*B.shape[1]), domain)
    I = DomainMatrix.eye(4, domain)
    moved = R*kron(I, H.inv()).transpose()
    if 'common_basis' in data:
        B = matrix(data['common_basis'])
        assert B.shape == (4, 4) and is_unit(B.det())
        moved = moved*kron(B, B).transpose()
    charts = []
    def contains(source, target):
        pivots = list(target.rref()[1])
        assert len(pivots) == 6
        minor = target.extract(range(6), pivots)
        det = minor.det()
        assert is_unit(det)
        assert (source - source.extract(range(6), pivots)*minor.inv()*target).is_zero_matrix
        charts.append(pivots)
    contains(R*kron(H, H).transpose(), R)
    contains(moved, T)
    contains(T, moved)
    return {'coefficient_field': 'Q(zeta_'+str(order)+')('+','.join(map(str, symbols))+')',
            'unit_parameters': sorted(units),
            'all_input_denominators_are_Laurent_units': True,
            'automorphism_and_both_target_inclusions': True,
            'common_basis_checked': 'common_basis' in data,
            'all_three_row_charts_are_Laurent_units': True,
            'row_chart_columns': charts,
            'scope': 'All values with the specified parameters invertible. '
                     'AS and component membership require the structural proof.'}


def gauge_certificate(path):
    data = json.loads(Path(path).read_text())
    symbols = tuple(sp.Symbol(name) for name in data.get('symbols', []))
    local = {str(x): x for x in symbols} | {'I': sp.I}
    extensions = [sp.sympify(v) for v in data.get('extensions', ['I'])]
    assert all(not v.free_symbols and not v.has(sp.Float) and v.is_algebraic for v in extensions)
    coefficient_field = sp.QQ.algebraic_field(*extensions)

    def parse(value):
        value = sp.cancel(sp.sympify(value, locals=local))
        assert value.free_symbols <= set(symbols) and not value.has(sp.Float)
        return value

    units = [sp.Poly(parse(v), *symbols, domain=coefficient_field)
             for v in data.get('unit_polynomials', [])]
    assert symbols and all(not p.is_zero for p in units)

    def polynomial_unit(value):
        p = sp.Poly(value, *symbols, domain=coefficient_field)
        if p.is_zero:
            return False
        for unit in units:
            while True:
                common = p.gcd(unit)
                if common.total_degree() == 0:
                    break
                p = p.exquo(common)
        return p.total_degree() == 0

    def unit(value):
        numerator, denominator = sp.fraction(sp.cancel(value))
        return polynomial_unit(numerator) and polynomial_unit(denominator)

    def matrix(rows):
        result = sp.Matrix([[parse(v) for v in row] for row in rows])
        assert all(polynomial_unit(sp.fraction(v)[1]) for v in result)
        return result

    relations = matrix(data['relations'])
    target = matrix(data['target_relations'])
    changes = [matrix(m) for m in data['generator_changes']]
    assert relations.shape == target.shape == (6, 16)
    assert len(changes) == 4 and all(m.shape == (4, 4) and unit(m.det()) for m in changes)
    columns = data['minor_columns']
    assert len(columns) == len(set(columns)) == 6 and all(0 <= j < 16 for j in columns)
    target_minor = target[:, columns]
    determinant = sp.factor(target_minor.det())
    assert unit(determinant)
    normalized = target_minor.inv() * target
    determinants = []
    for position in range(4):
        moved = relations * sp.kronecker_product(changes[position], changes[(position + 1) % 4]).T
        minor = moved[:, columns]
        determinant = sp.factor(minor.det())
        assert unit(determinant)
        assert all(sp.cancel(v) == 0 for v in minor.inv() * moved - normalized)
        determinants.append(str(determinant))
    return {'coefficient_field': str(coefficient_field) + ' in the listed symbols',
            'unit_polynomials': data.get('unit_polynomials', []),
            'all_input_denominators_and_chart_determinants_are_units': True,
            'four_edge_chart_determinants': determinants,
            'conclusion': 'Period4 generator changes give the same target relation plane at every integer edge.'}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input")
    parser.add_argument("--twist")
    parser.add_argument("--gauge")
    args = parser.parse_args()
    assert sum(bool(v) for v in (args.input, args.twist, args.gauge)) <= 1
    if args.gauge:
        result = gauge_certificate(args.gauge)
    else:
        result = twist_certificate(args.twist) if args.twist else (certificate(args.input) if args.input else self_check())
    print(json.dumps({"status": "PASS", **result}, indent=2))
