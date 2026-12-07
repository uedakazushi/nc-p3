#!/usr/bin/env python3
"""Exact opposite-pair symmetric tangent and the all-coefficient p=q identity.

Run from the repository root:
    python computations/verify_central_pbw_bisymmetric.py
    python computations/verify_central_pbw_bisymmetric.py --output /tmp/pbw-bisymmetric.json

No generated input JSON is needed.  The adapted transverse basis is rebuilt
by verify_central_pbw_obstructions.build_transverse_data.  The default is
summary JSON on stdout; --output writes the full basis certificate.
This checks the fixed-subspace tangent image plus the tensor identity.
Identifying it with the whole bisymmetrizable scheme germ requires the
manuscript's separate local symmetrizer-normalization argument.
"""

from itertools import combinations_with_replacement
import argparse
import json
from pathlib import Path

import sympy as sp

import verify_central_pbw_rank_six_tangent as base
import verify_central_pbw_obstructions as second


def gamma(vector):
    return sp.Matrix([(-1 if word[1] < 3 else 1)
                      * (-1 if word[3] < 3 else 1) * value
                      for word, value in zip(base.WORDS, vector)])


def permute(vector, positions):
    result = sp.zeros(256, 1)
    for word, value in zip(base.WORDS, vector):
        result[base.INDEX[tuple(word[i] for i in positions)]] = value
    return result


def symbolic_pbw_identity():
    p, s = sp.symbols("p s")
    beta = sp.symbols("beta0:3")
    entries = {(i, j): sp.Symbol(f"alpha{i}{j}")
               for i, j in combinations_with_replacement(range(3), 2)}
    alpha = sp.Matrix(3, 3, lambda i, j: entries[tuple(sorted((i, j)))])
    pure, total = [], []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        relation = {(j, k): p, (k, j): p, (i, i): s, (3, 3): -beta[i]}
        pure.append(dict(relation))
        for j in range(3):
            relation[(3, j)] = -alpha[i, j] / 2
            relation[(j, 3)] = -alpha[i, j] / 2
        total.append(relation)
    transformed = gamma(base.potential(total))
    transformed_pure = gamma(base.potential(pure))
    expected_alpha = sp.zeros(256, 1)
    for i in range(3):
        for j in range(3):
            expected_alpha[base.INDEX[(3, i, 3, j)]] -= alpha[i, j]
            expected_alpha[base.INDEX[(i, 3, j, 3)]] += alpha[i, j]
    assert all(sp.expand(x) == 0 for x in transformed - transformed_pure - expected_alpha)
    for swap in ((2, 1, 0, 3), (0, 3, 2, 1)):
        assert all(sp.expand(x) == 0 for x in permute(transformed, swap) - transformed)
    for swap in ((1, 0, 2, 3), (0, 2, 1, 3), (0, 1, 3, 2)):
        assert all(sp.expand(x) == 0 for x in permute(transformed_pure, swap) - transformed_pure)
    return {"coefficient_variables": 11,
            "arbitrary_symmetric_alpha_and_beta": True,
            "alpha_term": "-sum_ij alpha_ij*(t xi t xj - xi t xj t)",
            "pure_p_equals_q_s_beta_part_fully_symmetric_after_gamma": True,
            "full_p_equals_q_PBW_tensor_fixed_by_02_and_13_after_gamma": True,
            "note": "gamma is an independent four-factor basis change; f need not be an automorphism when alpha is nonzero."}


def compute_bisymmetric():
    data = second.build_transverse_data()
    linear = data["linear"]
    orbit = data["orbit"]
    pairs = list(combinations_with_replacement(range(4), 2))
    classes = [(a, b) for a in pairs for b in pairs]
    signs = [(-1 if word[1] < 3 else 1) * (-1 if word[3] < 3 else 1) for word in base.WORDS]
    fixed_space = sp.Matrix(256, 100, lambda i, j:
        signs[i] if (tuple(sorted((base.WORDS[i][0], base.WORDS[i][2]))),
                     tuple(sorted((base.WORDS[i][1], base.WORDS[i][3])))) == classes[j] else 0)
    restricted = linear * fixed_space
    tangent = fixed_space * sp.Matrix.hstack(*restricted.nullspace())
    transverse = data["transverse"]
    full_basis = data["full_basis"]
    rows = data["pivot_rows"]
    coefficients = data["coefficient_map"] * tangent.extract(rows, range(tangent.cols))
    assert full_basis * coefficients == tangent
    projection = coefficients[61:, :]
    assert restricted.rank() == 54 and tangent.cols == 46
    assert orbit.row_join(tangent).rank() == 76
    assert projection.rank() == 15
    assert projection[9, :] == sp.zeros(1, tangent.cols)
    assert projection[[i for i in range(16) if i != 9], :].rank() == 15
    result = {
        "status": "PASS", "arithmetic": "exact rational and symbolic polynomial",
        "bisymmetric_ambient_dimension": 100,
        "restricted_linear_rank": 54,
        "bisymmetric_affine_tangent_dimension": 46,
        "orbit_plus_bisymmetric_rank": 76,
        "mod_orbit_dimension": 15,
        "transverse_equation": "y=z9=0",
        "symbolic_PBW_identity": symbolic_pbw_identity(),
        "scope": "A tangent calculation and an exact all-coefficient tensor identity. Formal components, AS certification, and Morse form use separate manuscript proofs.",
    }
    result["transverse_projection"] = [[str(x) for x in projection.row(i)] for i in range(16)]
    result["bisymmetric_tangent_basis"] = [
        {"".join(map(str, base.WORDS[row])): str(tangent[row, col])
         for row in range(256) if tangent[row, col]} for col in range(tangent.cols)]
    result["transverse_basis"] = [
        {"".join(map(str, base.WORDS[row])): str(transverse[row, col])
         for row in range(256) if transverse[row, col]} for col in range(16)]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="write the full rational basis certificate")
    args = parser.parse_args()
    result = compute_bisymmetric()
    if args.output:
        args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    omitted = {"transverse_projection", "bisymmetric_tangent_basis", "transverse_basis"}
    summary = {key: value for key, value in result.items() if key not in omitted}
    print(json.dumps(summary, ensure_ascii=False, separators=(",", ":")))


if __name__ == "__main__":
    main()
