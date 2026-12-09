#!/usr/bin/env python3
"""Four fixed-point certificate for an externally supplied positive two-periodic tensor.

The modular JSON contains prime and 256 tensor residues; the exact JSON contains
256 Q(i) coefficient strings. No source coefficients are stored. All-degree AS,
finite-point flatness, and ambient smoothness are separate hypotheses.
"""

import argparse
import itertools
import json
from pathlib import Path
import sympy as sp
from flint import nmod_mat
from sympy.polys.matrices import DomainMatrix
from verify_external_finite_window import linear_certificate

WORDS = list(itertools.product(range(4), repeat=4))
INDEX = {q: j for j, q in enumerate(WORDS)}


def exact_lengths(data, modular, imag):
    prime = modular["prime"]
    assert imag * imag % prime == prime - 1
    w = [sp.QQ_I.to_sympy(sp.QQ_I.from_sympy(sp.sympify(v))) for v in data["tensor"]]
    pivot = next(j for j, v in enumerate(w) if v)
    multiplier = sp.cancel(sp.Integer(modular["tensor"][pivot]) / w[pivot])
    assert multiplier
    w = [sp.expand(v * multiplier) for v in w]
    reduced = [sp.cancel(v.subs(sp.I, imag)) for v in w]
    assert [
        int(sp.numer(v)) * pow(int(sp.denom(v)), -1, prime) % prime for v in reduced
    ] == modular["tensor"]
    matrix = sp.Matrix(16, 16, w)
    other = sp.Matrix(16, 16, [matrix[4 * c + b, 4 * a + d] for a, b, c, d in WORDS])
    assert (
        len(
            DomainMatrix.from_Matrix(matrix.col_join(other))
            .convert_to(sp.QQ_I)
            .rref()[1]
        )
        == 11
    )
    assert matrix == matrix.T
    assert all(
        not v for q, v in zip(WORDS, w) if any(q[j] == q[(j + 1) % 4] for j in range(4))
    )
    table, pivots = DomainMatrix.from_Matrix(matrix.T).convert_to(sp.QQ_I).rref()
    assert len(pivots) == 6
    relations = table.to_Matrix()[:6, :]
    z = sp.symbols("z:6")
    answer = []
    for point in range(4):
        left, right = list(z[:3]), list(z[3:])
        left.insert(point, 1)
        right.insert(point, 1)
        equations = [
            sp.Poly(
                sum(
                    relations[k, 4 * i + j] * left[i] * right[j]
                    for i, j in itertools.product(range(4), repeat=2)
                ),
                *z
            )
            for k in range(6)
        ]
        assert all(f.TC() == 0 for f in equations)
        dimensions = []
        for cutoff in (2, 3, 4):
            monomials = [
                tuple(indices.count(j) for j in range(6))
                for degree in range(cutoff)
                for indices in itertools.combinations_with_replacement(range(6), degree)
            ]
            index = {m: j for j, m in enumerate(monomials)}
            rows = []
            for equation in equations:
                for monomial in monomials:
                    row = [0] * len(monomials)
                    for exponent, coefficient in equation.terms():
                        term = tuple(a + b for a, b in zip(monomial, exponent))
                        if term in index:
                            row[index[term]] = coefficient
                    if any(row):
                        rows.append(row)
            rank = len(
                DomainMatrix.from_Matrix(sp.Matrix(rows)).convert_to(sp.QQ_I).rref()[1]
            )
            dimensions.append(len(monomials) - rank)
        assert dimensions in ([1, 1, 1], [2, 3, 3])
        answer.append(dimensions)
    return answer


def verify(data, exact, imag):
    prime = data["prime"]
    assert sp.isprime(prime) and prime > 3
    w = data["tensor"]
    assert len(w) == 256 and all(isinstance(v, int) and 0 <= v < prime for v in w)
    matrix = nmod_mat(16, 16, w, prime)
    other = nmod_mat(16, 16, [w[INDEX[c, b, a, d]] for a, b, c, d in WORDS], prime)
    assert matrix == matrix.transpose() and other == other.transpose()
    assert matrix.rank() == other.rank() == 6
    reps = [
        q
        for q in WORDS
        if q <= q[2:] + q[:2] and all(q[j] != q[(j + 1) % 4] for j in range(4))
    ]
    assert len(reps) == 48
    assert all(
        not w[INDEX[q]] for q in WORDS if any(q[j] == q[(j + 1) % 4] for j in range(4))
    )
    basis = nmod_mat(
        [[int(q == r or q == r[2:] + r[:2]) for r in reps] for q in WORDS], prime
    )
    rows = []
    for cut, reverse in [(matrix, False), (other, True)]:
        kernel, dimension = cut.nullspace()
        assert dimension == 10
        for j, k in itertools.product(range(10), repeat=2):
            rows.append(
                [
                    int(
                        kernel[4 * (c if reverse else a) + b, j]
                        * kernel[4 * (a if reverse else c) + d, k]
                    )
                    for a, b, c, d in WORDS
                ]
            )
    equations = nmod_mat(rows, prime)
    full = []
    for a, b in itertools.combinations_with_replacement(range(16), 2):
        column = [0] * 256
        column[16 * a + b] = column[16 * b + a] = 1
        full.append(column)
    positive = 136 - (equations * nmod_mat(full, prime).transpose()).rank()
    framed = 48 - (equations * basis).rank()
    combined = nmod_mat(
        [
            [int(cut[i, j]) for j in range(16)]
            for cut in (matrix, other)
            for i in range(16)
        ],
        prime,
    )
    table, rank = combined.rref()
    a = sp.symbols("a:4")
    b = sp.symbols("b:4")
    relations = [
        sum(
            int(table[j, 4 * k + l]) * a[k] * b[l]
            for k, l in itertools.product(range(4), repeat=2)
        )
        for j in range(rank)
    ]
    for i, j in itertools.product(range(4), repeat=2):
        subs = (
            {a[k]: 0 for k in range(i)}
            | {b[k]: 0 for k in range(j)}
            | {a[i]: 1, b[j]: 1}
        )
        variables = a[i + 1 :] + b[j + 1 :]
        values = [f.subs(subs) for f in relations]
        if variables:
            assert list(sp.groebner(values, *variables, modulus=prime)) == (
                [1] if i != j else list(variables)
            )
        else:
            assert not any(int(v) % prime for v in values)
    lengths = exact_lengths(exact, data, imag)
    return {
        "status": "PASS",
        **linear_certificate(data),
        "positive_two_tangent_dimension": positive,
        "four_fixed_frame_tangent_dimension": framed,
        "frame_ambient_coordinates": 48,
        "fixed_point_relation_rank": rank,
        "fixed_projective_strata_checked": 16,
        "exact_local_dimensions_mod_m2_m3_m4": lengths,
        "scope": "Q(i) local lengths and modular rank/fixed-point certificate; no AS or global component identity inferred by the script.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--exact-input", required=True)
    parser.add_argument("--i-residue", type=int, default=22)
    args = parser.parse_args()
    print(
        json.dumps(
            verify(
                json.loads(Path(args.input).read_text()),
                json.loads(Path(args.exact_input).read_text()),
                args.i_residue,
            ),
            indent=2,
        )
    )
