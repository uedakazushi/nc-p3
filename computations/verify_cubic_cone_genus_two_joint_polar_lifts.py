#!/usr/bin/env python3
"""Exact polar-tensor certificates for node and cusp five-section models.

2026-12-02 / v1.  Python 3 and SymPy, exact QQ and finite-field minors.
Each fixed datum excludes every projection centre over characteristic zero.
Universal target identities and the manuscript's upper-kernel/minor argument
extend the exclusion to a nonempty open part of each ten-parameter chart.
No full-branch exclusion, base freedom or actual-window existence is asserted.
The coefficient algebra and rank certificate routines are reused from
cubic_cone_genus_two_coefficients.py.
"""

from __future__ import annotations

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys

import sympy as sp


def verify_universal_target(c, kind):
    """Eight target conditions over either entire ten-parameter chart.

    This gives the universal upper bound 16 for the 24 x 20 linear
    syzygy operator.  No generic numerical specialization is used here.
    """
    t, U, V = c.t, c.U, c.V
    r, tau, alpha, beta, g11, g12, g21, g22, a, b = sp.symbols(
        "r tau alpha beta g11 g12 g21 g22 a b")
    parameters = (r, tau, alpha, beta, g11, g12, g21, g22, a, b)
    datum = (1, 2, 0, 1, 2, 3, 5, 7, 1, 0)
    input_keys = ([(0, k) for k in range(2)]
                  + [(1, k) for k in range(4)]
                  + [(2, k) for k in range(1 if kind == "node" else 2,
                                              5 if kind == "node" else 6)])
    target_keys = [(j, k) for j in range(4) for k in range(3+2*j)]

    def row(terms, keys):
        return sp.Matrix([[terms.get(key, 0) for key in keys]])

    def value(q, u, degree, keys):
        return row({(j, k): q**k*u**(degree-j) for j, k in keys}, keys)

    joint_rows = (
        [{(1, 3): 1, (1, 0): -g11, (2, 1): -g12},
         {(2, 4): 1, (1, 0): -g21, (2, 1): -g22}]
        if kind == "node" else
        [{(1, 1): 1, (1, 0): -g11, (2, 2): -g12},
         {(2, 3): 1, (1, 0): -g21, (2, 2): -g22}])
    target_joint_rows = (
        [{(2, 6): 1, (2, 0): -g11, (3, 1): -g12},
         {(3, 7): 1, (2, 0): -g21, (3, 1): -g22}]
        if kind == "node" else
        [{(2, 1): 1, (2, 0): -g11, (3, 2): -g12},
         {(3, 3): 1, (2, 0): -g21, (3, 2): -g22}])
    F = sp.Matrix.vstack(
        *(row(q, input_keys) for q in joint_rows),
        value(tau, alpha, 2, input_keys), value(tau, beta, 2, input_keys),
        row({(j, k): scale*r**k for j, scale in ((0, -a), (1, -b), (2, 1))
             for jj, k in input_keys if jj == j}, input_keys))
    C = sp.Matrix.vstack(
        row({(3, 0): 1}, target_keys),
        row({(3, 8 if kind == "node" else 1): 1}, target_keys),
        value(tau, alpha, 3, target_keys), value(tau, beta, 3, target_keys),
        row({(0, k): r**k for k in range(3)}, target_keys),
        row({(j, k): scale*r**k for j, scale in ((1, -a), (2, -b), (3, 1))
             for k in range(3+2*j)}, target_keys),
        *(row(q, target_keys) for q in target_joint_rows))
    gamma = [1+t**3, t, t**2] if kind == "node" else [1, t**2, t**3]
    kappa = [(t-r)*U] + [q*V for q in gamma]
    identities = 0
    for i, k in enumerate(kappa):
        multiplication = sp.Matrix([
            [sp.Poly(k*t**l*U**(2-j)*V**j, t, U, V).coeff_monomial(
                t**m*U**(3-h)*V**h) for j, l in input_keys]
            for h, m in target_keys])
        relation = sp.zeros(8, 5)
        relation[2, 2] = k.subs({t: tau, U: alpha, V: 1})
        relation[3, 3] = k.subs({t: tau, U: beta, V: 1})
        if i:
            relation[5, 4] = k.subs({t: r, U: 0, V: 1})
        if i == 1:
            relation[6, 0] = relation[7, 1] = 1
        assert all(sp.expand(q) == 0 for q in C*multiplication-relation*F)
        identities += 80
    C0 = C.subs(dict(zip(parameters, datum)))
    F0 = F.subs(dict(zip(parameters, datum)))
    columns = ([0, 1, 3, 8, 14, 15, 16, 23] if kind == "node"
               else [0, 1, 3, 8, 9, 15, 16, 17])
    determinant = C0[:, columns].det()
    assert determinant == (10 if kind == "node" else -20)
    print(f"Universal {kind} target: {identities} polynomial identities PASS; "
          f"fixed 8 x 8 target minor = {determinant}.", flush=True)
    return F0, C0, {
        "parameter_order": [str(q) for q in parameters],
        "fixed_datum": list(datum),
        "target_dimension": 24,
        "universal_target_constraints": 8,
        "symbolic_identities_checked": identities,
        "minor_rows": list(range(8)),
        "minor_columns": columns,
        "minor_exact_at_datum": int(determinant),
    }


def verify_case(c, kind):
    print(f"CASE {kind}", flush=True)
    universal_F0, universal_C0, universal_target = verify_universal_target(c, kind)
    residual_dimension = 3 if kind == "node" else 4

    t, U, V = c.t, c.U, c.V
    Y = sp.symbols("Y0:5")
    coefficients = sp.symbols("a0 a1 b0 b1 b2 b3 d0 d1 d2 d3")
    a0, a1, b0, b1, b2, b3, d0, d1, d2, d3 = coefficients
    f = ((a0+a1*t)*U**2
         + (b0+b1*t+b2*t**2+b3*t**3)*U*V
         + t**(1 if kind == "node" else 2)*(d0+d1*t+d2*t**2+d3*t**3)*V**2)
    joint_conditions = ([b3-2*b0-3*d0, d3-5*b0-7*d0] if kind == "node"
                        else [b1-2*b0-3*d0, d1-5*b0-7*d0])
    conditions = [
        *joint_conditions,
        f.subs({t: 2, U: 0, V: 1}),
        f.subs({t: 2, U: 1, V: 1}),
        d0+d1+d2+d3-a0-a1,
    ]
    constraints = sp.Matrix([[sp.diff(q, z) for z in coefficients]
                             for q in conditions])
    assert constraints == universal_F0
    assert constraints.rank() == 5
    basis = [sp.Matrix(c.primitive(q)) for q in constraints.nullspace()]
    assert len(basis) == 5
    assert all(constraints*q == sp.zeros(5, 1) for q in basis)
    g = [sp.expand(f.subs(dict(zip(coefficients, q)))) for q in basis]
    W = sp.Matrix([[sp.Poly(p, t, U, V).coeff_monomial(
                         t**k*U**(2-j)*V**j) for j, k in c.INPUT_KEYS]
                   for p in g])
    assert W.rank() == 5
    sections = [c.input_section(W.row(i)) for i in range(5)]
    kappa = [
        {(0, 0): -1, (0, 1): 1},
        ({(1, 0): 1, (1, 3): 1} if kind == "node" else {(1, 0): 1}),
        {(1, 1 if kind == "node" else 2): 1},
        {(1, 2 if kind == "node" else 3): 1},
    ]
    kk = sp.Matrix([c.expression(q, 1) for q in kappa])
    input_pairs = list(combinations_with_replacement(range(5), 2))
    products = [c.multiply(sections[i], sections[j]) for i, j in input_pairs]
    count = len(input_pairs)
    operator = sp.zeros(4*len(c.OUTPUT_KEYS), len(c.PAIRS)*count)
    for h, (i, j) in enumerate(c.PAIRS):
        for m, product in enumerate(products):
            entries = [(i, j)] if i == j else [(i, j), (j, i)]
            for target, source in entries:
                for key, coefficient in c.multiply(product, kappa[source]).items():
                    assert key in c.OUT_INDEX
                    operator[54*target+c.OUT_INDEX[key], count*h+m] += coefficient
    assert operator.shape == (216, 150)

    # Independent expansion of all 150 columns, without dictionary products.
    expanded = [[sp.Poly(g[a]*g[b]*kk[source], t, U, V)
                 for source in range(4)] for a, b in input_pairs]
    direct = sp.zeros(216, 150)
    for h, (i, j) in enumerate(c.PAIRS):
        entries = [(i, j)] if i == j else [(i, j), (j, i)]
        for m in range(count):
            for target, source in entries:
                for (kt, ku, kv), coefficient in expanded[m][source].terms():
                    assert ku+kv == 5 and (kv, kt) in c.OUT_INDEX
                    direct[54*target+c.OUT_INDEX[kv, kt], count*h+m] = coefficient
    assert direct == operator
    print("PASS: independent 216 x 150 coefficient operators agree.", flush=True)

    kernel, certificate = c.exact_kernel(operator)
    result = {
        "scope": "Fixed rational datum, all centres; supports the proved open exclusion, not the whole branch.",
        "kind": kind,
        "data": {"double_parameter": 1, "remaining_parameter": 2,
                 "remaining_roots": [0, 1], "joint_identification": [[2, 3], [5, 7]],
                 "double_pencil": ["u^2+1", "u"]},
        "input_sections": [str(p) for p in g],
        "operator_shape": [216, 150],
        "rank_certificate": certificate,
        "kernel_dimension": len(kernel),
        "universal_target": universal_target,

    }
    print(f"QQ operator rank {certificate['rank']}; kernel dimension {len(kernel)}.",
          flush=True)
    print(f"Nonzero modular minor: {certificate['determinant_mod_prime']} "
          f"mod {certificate['prime']}.", flush=True)
    matrices = []
    substitution = dict(zip(Y, g))
    for index, vector in enumerate(kernel):
        N = sp.zeros(4)
        for h, (i, j) in enumerate(c.PAIRS):
            q = sum(vector[count*h+m]*Y[a]*Y[b]
                    for m, (a, b) in enumerate(input_pairs))
            N[i, j] = N[j, i] = q
        substituted = N.applyfunc(
            lambda q: sp.expand(q.subs(substitution, simultaneous=True)))
        assert all(sp.expand(q) == 0 for q in substituted*kk)
        matrices.append(N)
    print(f"All {len(kernel)} basis lifts: four direct substitution identities PASS.",
          flush=True)
    # Linear vector syzygies, using the same weighted coefficient algebra.
    linear_keys = [(j, k) for j in range(4) for k in range(3+2*j)]
    linear_index = {key: i for i, key in enumerate(linear_keys)}
    linear_operator = sp.zeros(24, 20)
    for i in range(4):
        for a in range(5):
            for key, coefficient in c.multiply(sections[a], kappa[i]).items():
                linear_operator[linear_index[key], 5*i+a] = coefficient
    linear_kernel, linear_certificate = c.exact_kernel(linear_operator)
    assert universal_C0*linear_operator == sp.zeros(8, 20)
    vectors = [
        sp.Matrix([sum(q[5*i+a]*Y[a] for a in range(5)) for i in range(4)])
        for q in linear_kernel
    ]
    for vector in vectors:
        direct_vector = vector.applyfunc(
            lambda q: sp.expand(q.subs(substitution, simultaneous=True)))
        assert sp.expand((direct_vector.T*kk)[0]) == 0
    result["linear_syzygies"] = {
        "operator_shape": [24, 20],
        "rank_certificate": linear_certificate,
        "dimension": len(linear_kernel),
        "basis": linear_kernel,
    }
    print(f"Linear vector syzygies: rank {linear_certificate['rank']}, "
          f"dimension {len(linear_kernel)}; direct identities PASS.", flush=True)

    def coefficients_of(N):
        return [
            sp.Poly(N[i, j], *Y).coeff_monomial(Y[a]*Y[b])
            for i, j in c.PAIRS for a, b in input_pairs
        ]

    symmetric_products = []
    for i, j in combinations_with_replacement(range(len(vectors)), 2):
        N = vectors[i]*vectors[j].T
        if i != j:
            N += vectors[j]*vectors[i].T
        q = c.primitive(coefficients_of(N))
        assert operator*sp.Matrix(q) == sp.zeros(216, 1)
        symmetric_products.append(q)
    products_matrix = sp.Matrix(symmetric_products).T
    _, product_certificate = c.exact_kernel(products_matrix)
    result["symmetric_product_rank_certificate"] = product_certificate
    print(f"Symmetric products span {product_certificate['rank']} "
          f"of {len(kernel)} quadratic lifts.", flush=True)
    all_columns = sp.Matrix(symmetric_products+kernel).T
    rows, columns = c.modular_pivots(all_columns)
    assert len(columns) == len(kernel)
    assert columns[:len(symmetric_products)] == list(range(len(symmetric_products)))
    decomposed = [list(all_columns.col(j)) for j in columns]
    result["decomposed_basis"] = [[int(x) for x in q] for q in decomposed]
    result["decomposed_product_dimension"] = len(symmetric_products)
    assert len(vectors) == 4 and len(symmetric_products) == 10
    assert len(decomposed) == 10+residual_dimension

    def polynomial_matrix(q):
        N = sp.zeros(4)
        for h, (i, j) in enumerate(c.PAIRS):
            N[i, j] = N[j, i] = sum(
                q[count*h+m]*Y[a]*Y[b] for m, (a, b) in enumerate(input_pairs))
        return N

    decomposed_matrices = [polynomial_matrix(q) for q in decomposed]
    polar_matrices = [
        sp.Matrix.vstack(*(sp.hessian(N[i, j], Y) for i, j in c.PAIRS))
        for N in decomposed_matrices
    ]

    # All centres, including non-rational ones, are handled at once.
    # If a lift in S + R descends along a nonzero centre c, its residual
    # coefficients a obey Z*(a tensor c)=0, where Z annihilates all polar
    # derivatives of the symmetric-product subspace S.  A one-dimensional
    # kernel generated by a tensor of rank >=2 contains no such nonzero
    # decomposable tensor.
    P = sp.Matrix.hstack(*polar_matrices[:10])
    R = sp.Matrix.hstack(*polar_matrices[10:])
    prows, pcols = c.modular_pivots(P.T)
    assert len(pcols) == 16
    selected = P.T.extract(prows, range(P.rows))
    null_rows = selected.to_DM().nullspace().to_Matrix()
    T = sp.Matrix([c.primitive(null_rows.row(i))
                   for i in range(null_rows.rows)])
    assert T.shape == (34, 50) and T*P == sp.zeros(34, 50)
    trows, tcols = c.modular_pivots(T)
    assert len(tcols) == 34
    pminor = c.determinant_mod(P.T.extract(prows, pcols), c.PRIME)
    tminor = c.determinant_mod(T.extract(trows, tcols), c.PRIME)
    assert pminor and tminor
    Z = T*R
    residual_kernel, residual_certificate = c.exact_kernel(Z)
    assert residual_certificate["rank"] == 5*residual_dimension-1
    assert len(residual_kernel) == 1
    residual_tensor = sp.Matrix(residual_dimension, 5, residual_kernel[0])
    tensor_rows, tensor_cols = c.modular_pivots(residual_tensor)
    assert len(tensor_cols) >= 2
    tensor_minor = residual_tensor.extract(tensor_rows[:2], tensor_cols[:2]).det()
    assert tensor_minor != 0
    vertex_coefficients = [sp.Poly(q, U, V).coeff_monomial(U**2) for q in g]
    vertex_line = sp.Matrix([[sp.expand(q).coeff(t, i)
                             for q in vertex_coefficients] for i in range(2)])
    assert vertex_line.rank() == 2 and residual_tensor.rank() == 2
    assert vertex_line.col_join(residual_tensor).rank() == 2
    result["fixed_vertex_line_observation"] = {
        "line_basis": [[int(q) for q in row] for row in vertex_line.tolist()],
        "line_rank": 2, "tensor_rank": 2, "joined_rank": 2,
        "scope": "Exact equality of row spaces for this fixed datum only; no universal claim.",
    }
    result["all_centres_certificate"] = {
        "product_derivative_shape": [50, 50],
        "product_derivative_rank": 16,
        "product_transpose_minor_rows": prows,
        "product_transpose_minor_columns": pcols,
        "product_transpose_minor_mod_prime": pminor,
        "left_annihilator": [[int(q) for q in row] for row in T.tolist()],
        "left_annihilator_minor_rows": trows,
        "left_annihilator_minor_columns": tcols,
        "left_annihilator_minor_mod_prime": tminor,
        "residual_rank_certificate": residual_certificate,
        "residual_tensor": [[int(q) for q in row]
                            for row in residual_tensor.tolist()],
        "tensor_minor_rows": tensor_rows[:2],
        "tensor_minor_columns": tensor_cols[:2],
        "tensor_minor_exact": int(tensor_minor),
        "conclusion": "Every descending lift lies in the symmetric-product subspace.",
    }
    print(f"All centres: derivative span rank 16; residual operator rank {5*residual_dimension-1}; "
          f"kernel tensor has nonzero 2x2 minor {tensor_minor}.", flush=True)
    print("PASS: every descending lift is L*A*L^t, hence has square or zero determinant.",
          flush=True)

    result["conclusion"] = (
        "For this fixed five-section datum every four-section quadratic lift "
        "has square or zero determinant; an integral nonzero octic determinant "
        "is impossible for every projection centre over any characteristic-zero field extension.")
    result["kernel_basis"] = kernel
    print(result["conclusion"], flush=True)
    return result


def main():
    parser = argparse.ArgumentParser()
    here = Path(__file__).resolve().parent
    parser.add_argument("--repo", type=Path,
                        default=here.parent if here.name == "computations" else here / "nc-p3")
    parser.add_argument("--case", choices=("node", "cusp", "all"), default="all")
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.repo / "computations"))
    import cubic_cone_genus_two_coefficients as c
    kinds = ("node", "cusp") if args.case == "all" else (args.case,)
    result = {"version": 1, "date": "2026-12-02",
              "scope": "Exact certificates for the stated fixed data and universal target identities; see manuscript for open-set proof.",
              "cases": {kind: verify_case(c, kind) for kind in kinds}}
    if args.json:
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+"\n")
        print(f"Saved exact certificate to {args.json}", flush=True)


if __name__ == "__main__":
    main()
