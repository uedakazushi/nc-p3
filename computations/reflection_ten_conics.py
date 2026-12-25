"""Incidence and fixed-divisor calculations for ten-node symmetroids."""

from collections import Counter
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import re

import sympy as sp


def rows():
    """Use the actual representatives in the existing fourteen-row table."""
    text = Path(__file__).resolve().parents[1].joinpath(
        "sections", "reflection_reye_table.tex").read_text(encoding="utf-8")
    table = text.split(r"\begin{array}{c|r|l|r|r}", 1)[1].split(r"\end{array}", 1)[0]
    pairs = list(combinations(range(5), 2))
    for raw in table.splitlines():
        pieces = [x.strip() for x in raw.split("&")]
        if len(pieces) != 5 or not pieces[1].isdigit():
            continue
        if pieces[0]:
            root = pieces[0]
        k = int(pieces[1])
        if k == 10:
            lines = [set(pairs.index(p) for p in combinations(triple, 2))
                     for triple in combinations(range(5), 3)]
        else:
            lines = [set(map(int, triple)) for triple in re.findall(r"\d{3}", pieces[2])]
        if len(lines) != k or any(len(s) != 3 for s in lines):
            raise ValueError("unexpected table entry")
        yield root, lines


def configuration(lines):
    return sp.Matrix(len(lines), len(lines),
                     lambda i, j: int(lines[i].isdisjoint(lines[j])))


def intersections(graph):
    """Pairings with H, H', E_i, E'_i in this order."""
    k = graph.rows
    gram = sp.zeros(2+2*k)
    gram[:2, :2] = sp.Matrix([[4, 6], [6, 4]])
    for i in range(k):
        a, b = 2+i, 2+k+i
        gram[a, a] = gram[b, b] = -2
        gram[0, b] = gram[b, 0] = 1
        gram[1, a] = gram[a, 1] = 1
    if k:
        gram[2:k+2, k+2:] = graph
        gram[k+2:, 2:k+2] = graph
    B = sp.Matrix([-2, 2]+[1]*k+[0]*k)
    return gram, B


def fiber_dimension(graph):
    k = graph.rows
    valences = list(graph*sp.ones(k, 1))
    if k == 10:
        return 4
    return int((k == 4 and not any(valences)) or (k == 6 and 3 in valences))


def pentahedron():
    """Evaluate quartic gradients at the ten fixed points of a pentahedron."""
    x = sp.symbols('x:4')
    basis = [sp.Mul(*word) for word in combinations_with_replacement(x, 4)]
    pts = [(sp.eye(5)[:, i]-sp.eye(5)[:, j])[:4, 0] for i, j in combinations(range(5), 2)]
    derivatives = sp.Matrix([[f.diff(v) for f in basis] for v in x])
    return sp.Matrix.vstack(*(derivatives.xreplace(dict(zip(x, v))) for v in pts))


if __name__ == '__main__':
    counts = Counter()
    for root, lines in rows():
        g = configuration(lines)
        d = fiber_dimension(g)
        counts[d] += 1
        print(root, len(lines), sorted(g*sp.ones(len(lines), 1)), d)
    print('Dimensions:', sorted(counts.items()))
    mat = pentahedron()
    print('Pentahedral gradients:', mat.shape, mat.to_DM().rank())
