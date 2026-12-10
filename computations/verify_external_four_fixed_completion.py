#!/usr/bin/env python3
"""Exact fixed-(D,h) completion fibers in the four-fixed-point frame.

Use --walsh for the public anchor, or supply an external tensor and optional
slot_bases/extensions as in verify_external_four_fixed_orientation.py.
No external coefficient table is included. AS regularity and ambient
component membership are NOT inferred from these rank-six equations.
"""
import argparse
from itertools import product, combinations
import json
from pathlib import Path

import sympy as s
from flint import fmpq_mat
from sympy.polys.matrices import DomainMatrix as DM

WORDS = list(product(range(4), repeat=4))
INDEX = {q: j for j, q in enumerate(WORDS)}
A = [1, 2, 3, 4, 8, 12]
B = [6, 7, 9, 11, 13, 14]


def universal_cross_space():
    reps = [q for q in WORDS if q <= q[2:]+q[:2]
            and all(q[j] != q[(j+1) % 4] for j in range(4))]
    variables = s.symbols('v:48')
    assert len(reps) == 48

    def w(q):
        return (variables[reps.index(min(q, q[2:]+q[:2]))]
                if all(q[j] != q[(j+1) % 4] for j in range(4)) else s.S.Zero)

    m = s.Matrix(16, 16, [w(q) for q in WORDS])
    n = s.Matrix(16, 16, [w((c, b, a, d)) for a, b, c, d in WORDS])
    c, k = m.extract(A, B), (m-n).extract(A, B)
    cv = sorted(set().union(*(z.free_symbols for z in c)), key=str)
    kernel = s.linear_eq_to_matrix(list(k), cv)[0].nullspace()
    assert len(cv) == 24 and len(kernel) == 18
    cross_basis = [c.subs(dict(zip(cv, col))) for col in kernel]
    e = m.extract(B, B)
    zero_positions = [(i, j) for i in range(6) for j in range(i, 6)
                      if e[i, j] == 0]
    assert len(zero_positions) == 9
    assert len(set().union(*(z.free_symbols for z in e))) == 12
    return cross_basis, zero_positions


def rational_hilbert_prefix(w):
    """Exact quadratic quotient dimensions through degree five, at both parities."""
    relations = []
    for shift in range(2):
        order = tuple((shift+j) % 4 for j in range(4))
        cut = s.Matrix(16, 16, [w[INDEX[tuple(q[order.index(j)] for j in range(4))]]
                                for q in WORDS])
        rows = cut.rref()[0][:6, :]
        assert all(z.is_Rational for z in rows)
        relations.append([[str(z) for z in row] for row in rows.tolist()])
    prefixes = []
    for parity in range(2):
        dimensions = [1, 4, 10]
        for degree in (3, 4, 5):
            words = list(product(range(4), repeat=degree))
            index = {q: j for j, q in enumerate(words)}
            rows = []
            for slot in range(degree-1):
                for relation in relations[(parity+slot) % 2]:
                    for other in product(range(4), repeat=degree-2):
                        row = [0]*len(words)
                        for a, b in product(range(4), repeat=2):
                            row[index[other[:slot]+(a, b)+other[slot:]]] = relation[4*a+b]
                        rows.append(row)
            _, rank = fmpq_mat(rows).rref()
            dimensions.append(len(words)-rank)
        prefixes.append(dimensions)
    return prefixes


def certificate(data, expected_degree=None, hilbert_obstruction=False):
    extensions = [s.sympify(z) for z in data.get('extensions', ['I'])]
    field = s.QQ.algebraic_field(*extensions)

    def normal(z):
        return field.to_sympy(field.from_sympy(s.expand(z)))

    w = list(map(s.sympify, data['tensor']))
    assert len(w) == 256
    for slot, raw in enumerate(data.get('slot_bases', [])):
        base = s.Matrix(raw).applyfunc(s.sympify)
        assert base.shape == (4, 4) and normal(base.det())
        w = [normal(sum(base[q[slot], j] * w[INDEX[q[:slot]+(j,)+q[slot+1:]]]
                        for j in range(4))) for q in WORDS]
    assert len(data.get('slot_bases', [])) in (0, 4)
    assert all(normal(w[INDEX[q]]-w[INDEX[q[2:]+q[:2]]]) == 0 for q in WORDS)
    assert all(not normal(value) for q, value in zip(WORDS, w)
               if any(q[j] == q[(j+1) % 4] for j in range(4)))
    m = s.Matrix(16, 16, w)
    n = s.Matrix(16, 16, [w[INDEX[c, b, a, d]] for a, b, c, d in WORDS])
    md = DM.from_Matrix(m).convert_to(field)
    nd = DM.from_Matrix(n).convert_to(field)
    assert len(md.rref()[1]) == len(nd.rref()[1]) == 6
    d = md.extract(A, A)
    assert d.det() and d == nd.extract(A, A)
    assert md.extract(B, B) == nd.extract(B, B)
    q = d.inv().to_Matrix()
    k = (m.extract(A, B)-n.extract(A, B)).applyfunc(normal)
    cross_basis, zero_positions = universal_cross_space()
    columns = [s.Matrix([normal(z) for z in k.T*q*c+c.T*q*k])
               for c in cross_basis]
    linear = DM.from_Matrix(s.Matrix.hstack(*columns)).convert_to(field)
    kernel = linear.nullspace().to_Matrix()
    basis = []
    for row in kernel.tolist():
        lead = next(z for z in row if z)
        row = [normal(z/lead) for z in row]
        basis.append(sum((z*c for z, c in zip(row, cross_basis)), s.zeros(6))
                     .applyfunc(normal))
    dimension = len(basis)
    assert dimension in (1, 2)
    variables = s.symbols('z:'+str(dimension))
    z = sum((t*b for t, b in zip(variables, basis)), s.zeros(6))
    e = k.T*q*k/4+z.T*q*z
    equations = [s.Poly(s.expand(e[i, j]), *variables, domain=field).as_expr()
                 for i, j in zero_positions]
    gb = s.groebner(equations, *variables, domain=field)
    assert gb.is_zero_dimensional
    leading = [p.LM(order=gb.order).exponents for p in gb.polys]
    bounds = [min(mon[j] for mon in leading if mon[j] and
                  all(not mon[k] for k in range(dimension) if k != j))
              for j in range(dimension)]
    standard = [mon for mon in product(*(range(b) for b in bounds))
                if not any(all(a <= b for a, b in zip(lead, mon)) for lead in leading)]
    degree = len(standard)
    solutions = s.solve_poly_system(list(gb), *variables, extension=extensions)
    assert solutions is not None and len(solutions) == degree
    points = [tuple(normal(z) for z in point) for point in solutions]
    assert len(set(points)) == degree
    span_dimension = len(DM.from_Matrix(s.Matrix(points)).convert_to(field).rref()[1])
    if degree == 4:
        assert dimension == span_dimension == 2
    assert all(tuple(normal(-z) for z in point) in points for point in points)
    assert all(any(z for z in point) for point in points)
    if expected_degree is not None:
        assert degree == expected_degree
    actual = (m.extract(A, B)-k/2).applyfunc(normal)
    completed = []
    excluded = []
    for point in points:
        zz = sum((t*b for t, b in zip(point, basis)), s.zeros(6)).applyfunc(normal)
        cc = (k/2+zz).applyfunc(normal)
        ee = (cc.T*q*cc).applyfunc(normal)
        ff = cc-k
        assert all(normal(x) == 0 for x in ee-ff.T*q*ff)
        assert all(not ee[i, j] for i, j in zero_positions)
        completed.append(zz)
        if hilbert_obstruction:
            full = s.zeros(16)
            for ii, i in enumerate(A):
                for jj, j in enumerate(A):
                    full[i, j] = d.to_Matrix()[ii, jj]
                for jj, j in enumerate(B):
                    full[i, j] = full[j, i] = cc[ii, jj]
            for ii, i in enumerate(B):
                for jj, j in enumerate(B):
                    full[i, j] = ee[ii, jj]
            tensor = list(full)
            corners = []
            for shift in range(2):
                for left in combinations(range(4), 2):
                    for right in combinations(range(4), 2):
                        if all(not normal(value) for word, value in zip(WORDS, tensor)
                               if word[shift] in left and word[shift+1] in right):
                            corners.append({'edge_parity': shift,
                                            'left': list(left), 'right': list(right)})
            if corners:
                assert zz != actual and zz != -actual
                prefix = rational_hilbert_prefix(tensor)
                assert prefix == [[1, 4, 10, 20, 35, 64]]*2
                excluded.append({'zero_relation_corners': corners,
                                 'exact_hilbert_prefixes': prefix})
    assert actual in completed
    if hilbert_obstruction:
        assert degree == 4 and len(excluded) == degree-2
    # Equality of dimension and the number of distinct field-rational points
    # proves the entire zero-dimensional algebra is reduced; no sample test.
    result = {'status': 'PASS', 'field': str(field),
            'cross_difference_zero_space_dimension': 18,
            'linear_rank': 18-dimension, 'linear_kernel_dimension': dimension,
            'scheme_length': degree, 'distinct_exact_points': degree,
            'solution_span_dimension': span_dimension,
            'entire_fiber_reduced': True, 'all_rank_six_completions_verified': True,
            'central_involution': 'Z -> -Z', 'involution_orbits': degree//2,
            'groebner_total_degrees': [p.total_degree() for p in gb.polys],
            'scope': 'Entire fixed-D,h rank-six fiber only; no AS or ambient-component inference.'}
    if hilbert_obstruction:
        result['excluded_completions'] = excluded
        result['scope'] = ('Entire rank-six fiber and exact degree-five exclusion of its extra pair. '
                           'All-degree AS of the retained pair uses the given source and reversal separately.')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--input', type=Path)
    source.add_argument('--walsh', action='store_true')
    parser.add_argument('--expected-degree', type=int)
    parser.add_argument('--hilbert-obstruction', action='store_true',
                        help='Certify the P fiber extra pair by exact rational degree-five ranks.')
    args = parser.parse_args()
    if args.walsh:
        from verify_four_fixed_walsh_anchor import tensor
        data = {'tensor': list(map(str, tensor()[0]))}
    else:
        data = json.loads(args.input.read_text())
    print(json.dumps(certificate(data, args.expected_degree, args.hilbert_obstruction), indent=2))
