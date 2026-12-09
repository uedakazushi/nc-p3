#!/usr/bin/env python3
"""Exact 38-coordinate chart for two free two-step point orbits.

This builds public universal Pfaffian equations, not a classification or
an AS test. The quantum example has a separate known all-degree AS proof.
Use --export PATH to save regenerable equations for further elimination.
--fiber-export PATH writes an optional Singular diagnostic for one F_97
linear fiber. Its factor degrees do not count geometric components.
"""

import argparse
from itertools import combinations, permutations, product
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def pfaffian(matrix):
    if matrix.rows == 0:
        return sp.S.One
    return sp.expand(
        sum(
            (-1) ** (j + 1)
            * matrix[0, j]
            * pfaffian(
                matrix.extract(
                    [a for a in range(1, matrix.rows) if a != j],
                    [a for a in range(1, matrix.rows) if a != j],
                )
            )
            for j in range(1, matrix.rows)
        )
    )


def build():
    words = list(product(range(4), repeat=4))
    index = {q: j for j, q in enumerate(words)}
    exchange = (1, 0, 3, 2)
    columns = []
    for q in words:
        r = q[2:] + q[:2]
        if (
            q >= r
            or q[0] == q[1]
            or q[2] == q[3]
            or q[2] == exchange[q[1]]
            or q[0] == exchange[q[3]]
        ):
            continue
        column = [0] * 256
        column[index[q]] = 1
        column[index[r]] = -1
        columns.append(column)
    assert len(columns) == 38
    z = sp.symbols("z:38")
    tensor = sp.Matrix(columns).T * sp.Matrix(z)
    pivots = ((1, 2, 3, 9, 11, 13), (0, 2, 3, 8, 10, 12))
    equations = []
    denominators = []
    for axes, chosen in zip(((0, 1, 2, 3), (1, 2, 3, 0)), pivots):
        order = [index[tuple(q[axes.index(j)] for j in range(4))] for q in words]
        cut = tensor[order, :].reshape(16, 16)
        assert cut + cut.T == sp.zeros(16)
        active = [j for j in range(16) if any(cut[j, k] != 0 for k in range(16))]
        assert len(active) == 12
        denominators.append(pfaffian(cut.extract(chosen, chosen)))
        other = [j for j in active if j not in chosen]
        equations.extend(
            pfaffian(cut.extract(chosen + (a, b), chosen + (a, b)))
            for a, b in combinations(other, 2)
        )
    assert denominators == [-z[32] * z[4] * z[7], -z[11] * z[28] * z[7]]
    assert len(equations) == 30 and all(
        sp.Poly(f, *z).total_degree() == 4 for f in equations
    )

    # Cyclic quantum point: six public commutation exponents, no external table.
    parameters = {
        edge: sp.I**exponent
        for edge, exponent in zip(combinations(range(4), 2), (1, 1, 3, 1, 1, 3))
    }
    quantum = sp.zeros(256, 1)
    for q in permutations(range(4)):
        coefficient = 1
        for j, k in combinations(range(4), 2):
            if q[j] > q[k]:
                coefficient *= -parameters[q[k], q[j]]
        quantum[index[q]] = sp.expand(coefficient)
    relations, p = (
        DomainMatrix.from_Matrix(quantum.reshape(16, 16).T).convert_to(sp.QQ_I).rref()
    )
    assert len(p) == 6
    relations = relations.extract(range(6), range(16)).to_Matrix()
    even = sp.Matrix.hstack(
        sp.Matrix([1, 1, 0, 0]),
        sp.Matrix([1, -1, 0, 0]),
        sp.Matrix([0, 0, 1, 1]),
        sp.Matrix([0, 0, 1, -1]),
    )
    odd = []
    for j in range(4):
        evaluation = sp.Matrix(
            6,
            4,
            lambda a, b: sum(relations[a, 4 * k + b] * even[k, j] for k in range(4)),
        )
        kernel = evaluation.nullspace()
        assert len(kernel) == 1
        odd.append(kernel[0])
    odd = sp.Matrix.hstack(*odd)
    assert even.det() != 0 and odd.det() != 0
    framed = sp.kronecker_product(even.T, odd.T, even.T, odd.T) * quantum
    values = {
        variable: framed[next(j for j, v in enumerate(column) if v)]
        for variable, column in zip(z, columns)
    }
    assert tensor.subs(values) == framed
    assert all(sp.expand(f.subs(values)) == 0 for f in equations)
    assert all(sp.expand(f.subs(values)) != 0 for f in denominators)
    jacobian = sp.Matrix(equations).jacobian(z).subs(values).applyfunc(sp.expand)
    rank = len(DomainMatrix.from_Matrix(jacobian).convert_to(sp.QQ_I).rref()[1])
    assert rank == 21

    # At the quantum point the three directions transverse to the smooth
    # five-center locus have torus weight zero. The weight-zero ambient
    # coordinates are precisely the 24 permutation words. Verify that their
    # tangent kernel consists of the ten diagonal-orbit directions and
    # three quantum directions; no finite-field rank estimate is used here.
    def exact_rank(matrix):
        return len(DomainMatrix.from_Matrix(matrix.applyfunc(sp.expand)).convert_to(sp.QQ_I).rref()[1])

    permutation_rows = [j for j, q in enumerate(words) if len(set(q)) == 4]
    schur_zero_weight = []
    negative_pairs = [(j, index[q[2:] + q[:2]]) for j, q in enumerate(words)
                      if q < q[2:] + q[:2]]
    assert len(negative_pairs) == 120
    negative_schur = []
    for axes in ((0, 1, 2, 3), (1, 2, 3, 0)):
        order = [index[tuple(q[axes.index(j)] for j in range(4))] for q in words]
        cut = DomainMatrix.from_Matrix(quantum[order, :].reshape(16, 16)).convert_to(sp.QQ_I)
        left = cut.transpose().nullspace(divide_last=True).to_Matrix()
        right = cut.nullspace(divide_last=True).to_Matrix()
        assert left.rows == right.rows == 10
        schur_zero_weight.extend(
            [left[a, 4 * words[j][axes[0]] + words[j][axes[1]]]
             * right[b, 4 * words[j][axes[2]] + words[j][axes[3]]]
             for j in permutation_rows]
            for a, b in product(range(10), repeat=2)
        )
        def coefficient(a, b, j):
            q = words[j]
            return left[a, 4 * q[axes[0]] + q[axes[1]]] * right[b, 4 * q[axes[2]] + q[axes[3]]]

        negative_schur.extend(
            [coefficient(a, b, j) - coefficient(a, b, k) for j, k in negative_pairs]
            for a, b in product(range(10), repeat=2)
        )
    weight_zero_dimension = 24 - exact_rank(sp.Matrix(schur_zero_weight))
    diagonal_orbit = sp.Matrix(
        [[quantum[j] * int(words[j][slot] == letter)
          for slot, letter in product(range(4), repeat=2)]
         for j in permutation_rows]
    )
    diagonal_rank = exact_rank(diagonal_orbit)
    assert (weight_zero_dimension, diagonal_rank) == (13, 10)

    kernel = DomainMatrix.from_Matrix(jacobian).convert_to(sp.QQ_I).nullspace(divide_last=True).transpose().to_Matrix()
    inverse_frame = sp.kronecker_product(even.T.inv(), odd.T.inv(), even.T.inv(), odd.T.inv())
    projected = (inverse_frame * sp.Matrix(columns).T * kernel)[permutation_rows, :]
    center_obstruction_rank = exact_rank(diagonal_orbit.row_join(projected)) - diagonal_rank
    assert center_obstruction_rank == 1
    annihilator = DomainMatrix.from_Matrix(diagonal_orbit.T).convert_to(sp.QQ_I).nullspace(divide_last=True).to_Matrix()
    frame_to_weight_zero = (inverse_frame * sp.Matrix(columns).T)[permutation_rows, :]
    center_rows = (annihilator * frame_to_weight_zero).applyfunc(sp.expand)
    center_kernel = DomainMatrix.from_Matrix(jacobian.col_join(center_rows)).convert_to(sp.QQ_I).nullspace(divide_last=True).transpose().to_Matrix()
    assert center_kernel.cols == 16
    gauge_indices = (32, 4, 7, 11, 28, 9)
    parameter_indices = (0, 8, 13, 18, 20, 30, 33, 34, 35, 36)
    coordinate_rank = exact_rank(center_kernel[list(gauge_indices + parameter_indices), :])
    assert coordinate_rank == 16
    negative_kernel = DomainMatrix.from_Matrix(sp.Matrix(negative_schur)).convert_to(sp.QQ_I).nullspace(divide_last=True).transpose().to_Matrix()
    negative_dimension = negative_kernel.cols
    negative_columns = sp.zeros(256, 120)
    for a, (j, k) in enumerate(negative_pairs):
        negative_columns[j, a], negative_columns[k, a] = 1, -1
    negative_projected = (negative_columns * negative_kernel)[permutation_rows, :]
    negative_center_rank = exact_rank(diagonal_orbit.row_join(negative_projected)) - diagonal_rank
    assert (negative_dimension, negative_center_rank) == (43, 3)
    return {
        "variables": list(map(str, z)),
        "equations": list(map(str, equations)),
        "pivots": list(map(str, denominators)),
    }, {
        "coefficient_field": "Q; quantum witness over Q(i)",
        "free_pair_frame_dimension": 38,
        "active_rows_per_cut": [12, 12],
        "principal_six_by_six_index_sets": pivots,
        "principal_pfaffians": list(map(str, denominators)),
        "quartic_equation_count": 30,
        "quantum_point_jacobian_rank": rank,
        "quantum_frame_tangent_dimension": 38 - rank,
        "quantum_weight_zero_tangent_dimension": weight_zero_dimension,
        "quantum_diagonal_orbit_dimension": diagonal_rank,
        "quantum_frame_five_center_obstruction_rank": center_obstruction_rank,
        "quantum_frame_five_center_tangent_dimension": 38 - rank - center_obstruction_rank,
        "quantum_negative_two_tangent_dimension": negative_dimension,
        "quantum_negative_two_five_center_tangent_dimension": negative_dimension - negative_center_rank,
        "quantum_central_etale_coordinate_indices": gauge_indices + parameter_indices,
        "quantum_central_coordinate_differential_rank": coordinate_rank,
        "scope": "A rank-six chart on the stated nonzero Pfaffian open. No AS test, "
        "irreducibility, local dimension, or I/Walsh component identity.",
    }


def export_diagnostic_fiber(equations, path):
    """One reproducible finite-field slice, not a generic-flatness claim."""
    z = sp.symbols("z:38")
    fixed = {32:46, 4:4, 7:55, 11:9, 28:51, 9:51,
             0:1, 8:4, 13:7, 18:10, 20:13, 30:16,
             33:19, 34:22, 35:25, 36:28}
    variables = ",".join(str(v) for j, v in enumerate(z) if j not in fixed)
    subs = {z[j]: value for j, value in fixed.items()}
    polynomials = [sp.expand(sp.sympify(f).subs(subs)) for f in equations["equations"]]
    source = (
        f"ring R=97,({variables}),dp;\noption(redSB);\nideal I="
        + ",\n".join(str(f).replace("**", "^") for f in polynomials)
        + ";\nideal G=slimgb(I);\nprint(\"dimension, length\");print(dim(G));print(vdim(G));\n"
        + f"ring S=97,({variables}),lp;\nideal H=fglm(R,G);\n"
        + "print(\"lex basis size\");print(size(H));\n"
        + "list factors=factorize(H[1]);ideal fs=factors[1];\n"
        + "print(\"univariate factor degrees, including constant\");\n"
        + "int j;for(j=1;j<=size(fs);j++){print(deg(fs[j]));}\n"
        + "print(\"factor multiplicities, including constant\");print(factors[2]);\nquit;\n"
    )
    path.write_text(source)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path)
    parser.add_argument("--fiber-export", type=Path)
    args = parser.parse_args()
    equations, result = build()
    if args.export:
        args.export.write_text(json.dumps(equations, indent=2) + "\n")
    if args.fiber_export:
        export_diagnostic_fiber(equations, args.fiber_export)
    print(json.dumps({"status": "PASS", **result}, indent=2))
