#!/usr/bin/env python3
"""Bilateral maximal minors versus slicing. The raw edges need no completion."""

from random import Random

import sympy as s
from finite_rank_recognition import (
    finite_edge,
    finite_edge_by_minors,
    finite_window,
    maximal_minors,
    minor_cokernel,
    sparse,
    point_fibers,
)
from verify_finite_rank_recognition import binary_sample, symmetric_sample
from verify_positive_rank_recognition import singular_extension, skew


def line(diagonal):
    rng = Random(1 if diagonal else 2)
    equations = []
    for _ in range(6):
        row = s.Matrix(4, 4, [rng.choice([0] * 4 + [1, -1]) for _ in range(16)])
        row[0, 0] = 0
        if diagonal:
            row[1, 1] = 0
            row[1, 0] = -row[0, 1]
        else:
            row[0, 1] = 0
        equations.append(sparse(row))
    return equations


def flip(rel):
    return [{4 * (k % 4) + k // 4: c for k, c in r.items()} for r in rel]


def check_edge(rel, expected, finite):
    mat = s.Matrix(6, 16, lambda i, j: rel[i].get(j, 0))
    assert mat.rank() == 6
    for edge, values in zip([rel, flip(rel)], expected):
        minors = maximal_minors(edge)
        assert [minor_cokernel(minors, n) for n in (4, 5, 6)] == values
        assert finite_edge_by_minors(edge) == finite
        assert finite_edge(edge) == finite


def check_window(w, finite, graph):
    edges = []
    for _ in range(4):
        assert w.rank() == 6 and w.reshape(4, 64).rank() == 4
        edges.append([sparse(r) for r in w.columnspace()])
        entries = list(w)
        w = s.Matrix(16, 16, [entries[64 * (j % 4) + j // 4] for j in range(256)])
    assert point_fibers(edges) == graph
    for j in range(4):
        assert finite_window(edges[j:] + edges[:j]) == finite
    for e in edges:
        assert finite_edge_by_minors(e) == finite_edge(e)
    assert all(finite_edge_by_minors(e) for e in edges) == finite


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_edge(line(False), [[20, 20, 20], [21, 22, 23]], False)
    check_edge(line(True), [[20, 20, 21]] * 2, False)
    check_edge(
        [sparse(r) for r in symmetric_sample().columnspace()], [[20] * 3] * 2, True
    )
    for w in (binary_sample(False), symmetric_sample()):
        check_window(w, True, True)
    check_window(skew([[1] * 4 for _ in range(4)]), False, True)
    check_window(singular_extension(), False, False)
    print("Both orientations and all starting positions agree with the slicing test.")
