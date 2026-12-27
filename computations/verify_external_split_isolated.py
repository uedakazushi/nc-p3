#!/usr/bin/env python3
"""Recognition of the equianharmonic five-line component Eq_5 for an externally supplied four-tensor.

Input JSON has 256 coefficient strings in lexicographic order. Coefficients
must belong to Q(sqrt(-3)); no source table or tensor is bundled. The supplied
two-plane decomposition is used in every slot. This checks the hypotheses of
the split inverse-window theorem and the spectral exclusion criterion; the
classification and all-degree conclusions are separate mathematical inputs.
"""

import argparse
import itertools
import json
from pathlib import Path

import sympy as sp


WORDS = list(itertools.product(range(4), repeat=4))
BITS = list(itertools.product(range(2), repeat=4))
FIELD = sp.QQ.algebraic_field(sp.sqrt(-3))


def exact(value):
    value = sp.sympify(value)
    assert not value.atoms(sp.Float), "Floating-point coefficients are forbidden"
    return FIELD.to_sympy(FIELD.from_sympy(value))


def rank(matrix):
    return matrix.to_DM(domain=FIELD).rank()


def verify(data, left=(0, 3), scale=72):
    assert len(data["tensor"]) == 256
    assert len(set(left)) == 2 and set(left) <= set(range(4))
    spaces = [tuple(left), tuple(j for j in range(4) if j not in left)]
    color = {j: c for c, space in enumerate(spaces) for j in space}
    w = dict(zip(WORDS, map(exact, data["tensor"])))
    assert all(not value or sum(color[j] for j in q) == 2 for q, value in w.items())
    scale = exact(scale)
    assert scale != 0
    cuts = []
    for start in range(4):
        order = tuple((start + j) % 4 for j in range(4))

        def entry(a, b, c, d):
            q = [0] * 4
            for position, letter in zip(order, (a, b, c, d)):
                q[position] = letter
            return w[tuple(q)]

        matrix = sp.Matrix(16, 16, lambda i, j: entry(i // 4, i % 4, j // 4, j % 4))
        assert rank(matrix) == 6
        ranks = []
        for degree in range(3):
            rows = [4 * a + b for a, b in itertools.product(range(4), repeat=2)
                    if color[a] + color[b] == degree]
            cols = [4 * c + d for c, d in itertools.product(range(4), repeat=2)
                    if color[c] + color[d] == 2 - degree]
            ranks.append(rank(matrix.extract(rows, cols)))
        assert ranks == [1, 4, 1]
        cuts.append(ranks)
        one = sp.Matrix(4, 64, lambda a, j: entry(a, j // 16, (j // 4) % 4, j % 4))
        assert rank(one) == 4

    def block_entry(bits, colors):
        return w[tuple(spaces[c][b] for c, b in zip(colors, bits))]

    pure = []
    for colors in ((0, 0, 1, 1), (0, 1, 1, 0), (1, 1, 0, 0), (1, 0, 0, 1)):
        def pure_entry(i, j):
            bits = (i // 2, i % 2, j // 2, j % 2)
            if colors[0] != colors[1]:
                bits = (j % 2, i // 2, i % 2, j // 2)
            return block_entry(bits, colors)
        matrix = sp.Matrix(4, 4, pure_entry)
        assert rank(matrix) == 1
        a, b = next((a, b) for a, b in itertools.product(range(4), repeat=2) if matrix[a, b])
        dets = [exact(sp.Matrix(2, 2, list(v)).det()) for v in (matrix[:, b], matrix[a, :])]
        assert all(dets)
        pure.append({"colors": colors, "factor_determinants": list(map(str, dets))})

    alternating = {q: block_entry(q, (0, 1, 0, 1)) for q in BITS}
    matrix = sp.Matrix(4, 4, lambda i, j: alternating[i // 2, i % 2, j // 2, j % 2])
    other = sp.Matrix(4, 4, lambda i, j: alternating[j % 2, i // 2, i % 2, j // 2])
    dets = [exact(m.det()) for m in (matrix, other)]
    assert all(dets)
    gram = sp.zeros(4)
    gram[0, 3] = gram[3, 0] = 1
    gram[1, 2] = gram[2, 1] = -1
    operator = (scale * gram * matrix.T * gram * matrix).applyfunc(exact)
    u = sp.Symbol("u")
    coefficients = list(map(exact, operator.charpoly(u).all_coeffs()))
    polynomial = sum(c * u ** (4 - j) for j, c in enumerate(coefficients))
    discriminant = exact(sp.discriminant(polynomial, u))
    e1, e3, e4 = -coefficients[1], -coefficients[3], coefficients[4]
    exclusion = exact(e3**2 - e1**2 * e4)
    assert discriminant != 0 and exclusion != 0
    return {"field": "Q(sqrt(-3))", "split": spaces, "adjacent_color_ranks": cuts,
            "one_letter_ranks": [4] * 4, "pure_blocks": pure,
            "alternating_determinants": list(map(str, dets)), "operator_scale": str(scale),
            "characteristic_polynomial": str(polynomial), "discriminant": str(discriminant),
            "e3_squared_minus_e1_squared_e4": str(exclusion),
            "result": "PASS: isolated split criterion"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--left", type=int, nargs=2, default=(0, 3))
    parser.add_argument("--scale", default="72")
    args = parser.parse_args()
    print(json.dumps(verify(json.loads(args.input.read_text()), args.left, args.scale), indent=2))


if __name__ == "__main__":
    main()
