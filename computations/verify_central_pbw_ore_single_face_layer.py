#!/usr/bin/env python3
"""Exact coefficient completion and quantum-background identities for the Ore layer.

Run from the repository root after placing this file under computations/.
The all-fiber assertion uses the cited theorem, not this finite calculation.
"""
import json
import sympy as sp

import verify_central_pbw_support_one_ore_four as ore


def main():
    a, b, C0, C1, C2 = sp.symbols("a b C0 C1 C2")
    rules = {
        (3, 0): {(0, 3): 1}, (1, 0): {(0, 1): a},
        (1, 3): {(3, 1): b}, (2, 0): {(0, 2): 1 / a},
        (2, 3): {(3, 2): 1 / b},
        (2, 1): {(1, 2): a * b, (0, 0): C2, (0, 3): C1, (3, 3): C0},
    }
    overlaps = [(2, 1, 3), (2, 1, 0), (2, 3, 0), (1, 3, 0)]
    for word in overlaps:
        assert ore.overlap_reduction(word, 0, rules) == ore.overlap_reduction(word, 1, rules)

    def cyc(word):
        result = sp.zeros(256, 1)
        for i in range(4):
            result[ore.base.INDEX[word]] += (-1) ** i
            word = word[1:] + word[:1]
        return result

    w0 = (-cyc((0, 1, 2, 3)) + cyc((0, 1, 3, 2)) / b
          + cyc((0, 2, 1, 3)) / (a * b) - cyc((0, 2, 3, 1)) / a
          - cyc((0, 3, 1, 2)) + cyc((0, 3, 2, 1)) / (a * b))
    tensor = (w0 - C2 * cyc((0, 0, 0, 3)) / (a * b)
              - C0 * cyc((0, 3, 3, 3)) / (a * b)
              - C1 * cyc((0, 3, 0, 3)) / (2 * a * b))
    assert ore.first_pair_reduction(tensor, rules).applyfunc(sp.factor).is_zero_matrix
    assert tensor[ore.base.INDEX[(3, 0, 1, 2)]] == 1
    for word in ore.base.WORDS:
        rotated = word[1:] + word[:1]
        assert sp.factor(tensor[ore.base.INDEX[word]] + tensor[ore.base.INDEX[rotated]]) == 0
        value = tensor[ore.base.INDEX[word]]
        if value == 0:
            continue
        weight = sum([1, -1, -1, 1][c] for c in word)
        assert weight in (0, 4)
        limit = value if weight == 0 else 0
        assert sp.factor(value.subs({C0: 0, C1: 0, C2: 0}) - limit) == 0

    q = sp.ones(4)
    entries = [(0, 1, a), (0, 2, 1 / a), (0, 3, sp.S.One),
               (1, 2, a * b), (1, 3, 1 / b), (2, 3, b)]
    for i, j, value in entries:
        q[i, j], q[j, i] = value, 1 / value
    tri = lambda i, j, k: sp.factor(q[i, j] * q[j, k] * q[k, i])
    faces = [tri(1, 2, 3), 1 / tri(0, 2, 3), tri(0, 1, 3), 1 / tri(0, 1, 2)]
    expected = [a * b**3, a / b, a / b, 1 / (a**3 * b)]
    assert all(sp.factor(value - goal) == 0 for value, goal in zip(faces, expected))
    assert all(sp.factor(sp.prod(q[i, j] for j in range(4))) == 1 for i in range(4))
    for s in range(3):
        alpha = [s, -1, -1, 2 - s]
        assert all(sp.factor(sp.prod(q[i, j] ** alpha[i] for i in range(4))) == 1 for j in [0, 3])
    P, kappa, _, R = expected
    assert sp.factor(P / kappa - b**4) == 0
    assert sp.factor(R / kappa - a**-4) == 0
    assert sp.factor(P / R - (a * b)**4) == 0
    assert sp.factor(P * kappa**2 * R) == 1
    print(json.dumps({
        "status": "PASS", "symbolic_PBW_overlaps": 4,
        "trace_words": 256, "constant_position_modes": 3,
        "faces": [str(sp.factor(value)) for value in faces],
        "scope": "Ore coefficient completion, cyclic trace, contraction, face open conditions; no independent proof of the existing whole-fiber theorem."
    }, separators=(",", ":")))


if __name__ == "__main__":
    main()
