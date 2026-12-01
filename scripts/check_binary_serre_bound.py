#!/usr/bin/env python3
"""Check finite ingredients of the first-impure-iterate bound 2 <= m <= 7.

2026-12-02 / v1. This script does NOT construct degree-29 path quotients.
It checks the orientation and fourth-factor basis change over Q, all four
compressed adjacent ranks, the Cartan action, and the numerical inequality.
The growth lower bound itself uses the three-letter block proof in
sections/single_binary_edge_obstruction.tex, applied directly to D(p*q*q').
The lower bound m>=2 uses the separate all-components F(B) certificate.
"""

from pathlib import Path
import sys

import sympy as sp

from check_binary_serre_obstruction import binary_tensor


def main():
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / 'computations'))
    from frobenius_tensor import digits, flatten, reconstructed_windows
    from two_window_ext import CutExt, add_scaled
    from verify_quartic_obstruction import relation_matrix

    tensor = binary_tensor()
    windows = reconstructed_windows(tensor)

    def reverse_pairs(window):
        return [{(b, a): value for (a, b), value in relation.items()}
                for relation in window]

    cut = CutExt(reverse_pairs(windows[1]), reverse_pairs(windows[0]))
    # Original order Q_0,U_1,Q_2,S_3; the cut uses Q_2,U_1,Q_0,S_3.
    reversed_tensor = {64 * c + 16 * b + 4 * a + d: value
                       for key, value in tensor.items()
                       for a, b, c, d in [digits(key)]}
    frame, coordinates = cut.frame('dual', 0, 3)
    assert len(frame) == 4
    coefficients = sp.Matrix(4, 4, lambda i, d:
                             reversed_tensor.get(4 * coordinates[i] + d, 0))
    assert coefficients.det() != 0
    for word in range(64):
        for d in range(4):
            assert sum(frame[i].get(word, 0) * coefficients[i, d]
                       for i in range(4)) == reversed_tensor.get(4 * word + d, 0)
    # The coevaluation fourth factor maps to the original S factor by G^t.
    # The U position and its first three letters are untouched.
    change = coefficients.T
    transformed = []
    for position, window in enumerate(cut.windows):
        target = []
        for relation in window:
            column = {}
            for (x, y), value in relation.items():
                if position == 2:
                    for d in range(4):
                        add_scaled(column, {(x, d): value * change[d, y]}, 1)
                elif position == 3:
                    for d in range(4):
                        add_scaled(column, {(d, y): value * change[d, x]}, 1)
                else:
                    add_scaled(column, {(x, y): value}, 1)
            target.append(column)
        transformed.append(target)
    reverse_windows = reconstructed_windows(reversed_tensor)
    for position in range(4):
        assert relation_matrix(transformed[position]).row_join(
            relation_matrix(reverse_windows[position])).rank() == 6

    compressed = {key: value for key, value in reversed_tensor.items()
                  if digits(key)[1] < 3}
    ranks = [flatten(compressed, pair)
             for pair in ((0, 1), (1, 2), (2, 3), (3, 0))]
    assert ranks == [6] * 4
    print('Q-CERTIFIED: cut completion equals order (Q_2,U_1,Q_0,S_3) '
          'up to a fourth-factor invertible basis change.', flush=True)
    print('Q-CERTIFIED: U-position is 1; compression to its three binary letters '
          'has adjacent ranks (6,6,6,6). The D(p*q*q\') block argument applies.',
          flush=True)

    cartan = sp.Matrix([[1, 0, 0, 0], [4, 1, 0, 0],
                       [10, 4, 1, 0], [20, 10, 4, 1]])
    serre = -cartan * cartan.T.inv()
    for iteration in range(8):
        values = serre ** iteration * cartan
        for endpoint in range(4):
            for start in range(4):
                degree = 4 * iteration + endpoint - start
                assert values[endpoint, start] == sp.binomial(degree + 3, 3)
    iteration, start, endpoint = 7, 1, 2
    degree = 4 * iteration + endpoint - start
    standard = int((serre ** iteration * cartan)[endpoint, start])
    growth = 4 * 3 ** 7
    assert degree == 29 and standard == 4960 and growth == 8748 > standard
    print(f'Q-CERTIFIED: start={start}, endpoint={endpoint}, iterate={iteration}, '
          f'path degree={degree}, K0 value={standard} < block lower bound={growth}.',
          flush=True)
    print('THEORETICAL CONSEQUENCE: if all F^0(B),...,F^7(B) were pure, '
          'their inductive ordinary-path identification would contradict this inequality. '
          'Together with the separate F(B) purity certificate, the first impure iterate '
          'satisfies 2 <= m <= 7. This growth argument alone does not locate it; '
          'check_binary_rank_gap.py separately certifies m*=2 and a one-dimensional Ext^2.',
          flush=True)


if __name__ == '__main__':
    main()
