#!/usr/bin/env python3
"""Exact calibration of mixed colon and quintic H3 on the known 20-point CI.

2026-12-02 / v2. The general theorems are in sections/finite_quintic_exactness.tex.
This finite test is not its proof and does not test nonreduced inputs.
Reuses the canonical finite-point fixture and the existing Koszul d3 map.

python scripts/check_finite_quintic_h3.py
"""

import argparse
from itertools import combinations
from pathlib import Path
import sys

import sympy as sp


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--repo', type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    sys.path.insert(0, str(args.repo / 'computations'))
    from verify_finite_square_chart import frame, products
    from verify_quartic_obstruction import quintic_d3_rank

    u, v = frame()
    uv = products(u, v)
    uuv = products(u, uv)
    uvv = products(v, uv)
    assert [m.rank() for m in (u, v, uv, uuv, uvv)] == [4, 4, 10, 16, 16]
    trace, = products(uv, uv).T.nullspace()
    assert all(trace)
    pairing = sp.diag(*trace)
    assert uv.T * pairing * uv == sp.zeros(16)
    assert v.T * pairing * uuv == sp.zeros(4, 64)
    assert u.T * pairing * uvv == sp.zeros(4, 64)

    normal = sp.Matrix.hstack(*uv.T.nullspace()).T
    for source, expected in ((u, v), (v, u)):
        equations = sp.Matrix.vstack(*(
            normal * sp.diag(*source[:, i]) for i in range(4)))
        assert equations.rank() == 16
        assert equations * expected == sp.zeros(40, 4)
    print('Q-PASS: mixed products (4,4,10,16,16), perfect trace, both colon kernels dimension4.')

    relations = [r.reshape(4, 4) for r in uv.nullspace()]
    for i in range(20):
        jacobian = sp.Matrix.vstack(*(
            (r * v.row(i).T).T.row_join(u.row(i) * r) for r in relations))
        assert jacobian.rank() == 6
    window = [{(a, b): r[a, b] for a in range(4) for b in range(4) if r[a, b]}
              for r in relations]
    reversed_window = [{(b, a): value for (a, b), value in r.items()} for r in window]
    windows = [window, reversed_window, window, reversed_window]
    ranks = [quintic_d3_rank(windows, i) for i in range(4)]
    assert ranks == [36] * 4
    print('Q-PASS: known reduced finite CI control, all twenty Jacobians rank6; '
          'quintic d3 ranks=(36,36,36,36).')

    # The same control has identified opposite coordinates. Its extra
    # evaluation deficiency is measured by the 24-by-24 alternation map.
    wedge_pairs = list(combinations(range(4), 2))
    alternation = sp.Matrix(24, 24, lambda row, col:
        (relations[col // 4][row // 6, wedge_pairs[row % 6][0]]
         if col % 4 == wedge_pairs[row % 6][1] else 0)
        - (relations[col // 4][row // 6, wedge_pairs[row % 6][1]]
           if col % 4 == wedge_pairs[row % 6][0] else 0))
    assert alternation.rank() == 20
    triple = sp.Matrix.hstack(*uuv.columnspace())
    evaluated_d2 = sp.Matrix(80, 6 * triple.cols, lambda row, col:
        sum(relations[col // triple.cols][row // 20, b] * v[row % 20, b]
            * triple[row % 20, col % triple.cols] for b in range(4)))
    assert evaluated_d2.rank() == 56
    assert 60 - evaluated_d2.rank() == 24 - alternation.rank() == 4
    assert 120 - evaluated_d2.rank() - 36 == 28
    print('Q-PASS: identified-tail control: Alt rank20, evaluated d2 rank56, '
          'epsilon4, reduced quintic H2 source dimension28.')


if __name__ == '__main__':
    main()
