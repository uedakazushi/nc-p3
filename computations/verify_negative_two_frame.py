#!/usr/bin/env python3
"""Exact 38-coordinate chart for two free two-step point orbits.

This builds public universal Pfaffian equations, not a classification or
an AS test. The quantum example has a separate known all-degree AS proof.
Use --export PATH to save regenerable equations for further elimination.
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
        "scope": "A rank-six chart on the stated nonzero Pfaffian open. No AS test, "
        "irreducibility, local dimension, or I/Walsh component identity.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path)
    args = parser.parse_args()
    equations, result = build()
    if args.export:
        args.export.write_text(json.dumps(equations, indent=2) + "\n")
    print(json.dumps({"status": "PASS", **result}, indent=2))
