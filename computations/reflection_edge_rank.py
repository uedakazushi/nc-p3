"""Recognize the elliptic octic cover component O_8 from one six-plane over QQ.

The labels B-singular and B-smooth describe O_8. B-smooth-in-W also records
membership in Q_30, the 30-nodal quartic component.

The input is six independent rows in four-by-four row-major order. A negative
answer does not test for existence of completions outside O_8.
"""
import argparse
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

from finite_rank_recognition import (I, alternating_system, bisymmetric,
                                     finite_edge_by_minors, rank_three_everywhere,
                                     sparse, sp)


def alternation(t):
    pairs = list(combinations(I, 2))
    return sp.Matrix([t[4*i+j, 4*k+l] - t[4*i+l, 4*k+j]
                      for (i, k), (j, l) in product(pairs, repeat=2)])


def kernel_matrix(rows):
    forms = []
    for i, j in combinations_with_replacement(range(6), 2):
        h = sp.zeros(6)
        h[i, j] = h[j, i] = 1
        forms.append(h)
    matrix = sp.Matrix.hstack(*(alternation(rows.T*h*rows) for h in forms))
    basis = matrix.to_DM().to_field().nullspace().to_Matrix()
    if basis.rows != 1:
        return 21-basis.rows, None
    h = sum((c*f for c, f in zip(basis, forms)), sp.zeros(6))
    return 20, h


def reflection(rows):
    """Return a label and, on success, the reconstructed standard tensor."""
    if rows.shape != (6, 16) or rows.rank() != 6 or any(x.is_Rational is not True for x in rows):
        raise ValueError("expected six independent QQ rows of length sixteen")
    rank, h = kernel_matrix(rows)
    if rank != 20 or not h.det():
        return None, None
    rel = [sparse(row) for row in rows.tolist()]
    if not all(rank_three_everywhere(rel, side) for side in (True, False)):
        return None, None
    w = rows.T*h*rows
    if finite_edge_by_minors(rel) and not bisymmetric(w):
        return None, None
    pairs = list(combinations_with_replacement(I, 2))
    opposite = sp.Matrix([[w[4*i+j, 4*k+l] for j, l in pairs] for i, k in pairs])
    rho = opposite.to_DM().rank()
    _, mat = alternating_system(w)
    d = 45-mat.rank()
    return {(6, 0): "B-singular", (8, 0): "B-smooth",
            (8, 1): "B-smooth-in-W"}[rho, d], w


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    data = json.loads(parser.parse_args().file.read_text())
    if (not isinstance(data, list) or len(data) != 6 or
            not all(isinstance(row, list) and len(row) == 16 and
                    all(type(x) in (int, str) for x in row) for row in data)):
        parser.error("expected six lists of sixteen integers or rational strings")
    label, tensor = reflection(sp.Matrix([[sp.Rational(x) for x in row] for row in data]))
    print(json.dumps(dict(reflection=label, tensor=None if tensor is None else list(map(str, tensor)))))
