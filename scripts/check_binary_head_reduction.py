#!/usr/bin/env python3
"""Certify and evaluate the small head reduction for the binary specimen.

2026-12-02 / v1. This verifies the head complexes, quotient projections,
tail descent, and the module-independent quadratic identities over Q.
It then checks the already established start-3 second Serre row using
the resulting smaller complex. It does not compute the remaining three
start rows of F^2(B), or infer their purity.

    python scripts/check_binary_head_reduction.py
"""

from pathlib import Path
import sys
import time

from check_binary_serre_obstruction import binary_tensor
from check_binary_second_serre import modular_rank, verify_module_relations


def main():
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / 'computations'))
    from frobenius_tensor import reconstructed_windows
    from two_window_ext import CutExt, PathRow, add_scaled
    from head_reduced_ext import HeadReducedExt

    started = time.monotonic()
    windows = reconstructed_windows(binary_tensor())

    def reverse_pairs(window):
        return [{(b, a): value for (a, b), value in relation.items()}
                for relation in window]

    cut = CutExt(reverse_pairs(windows[1]), reverse_pairs(windows[0]))
    reduced = HeadReducedExt(cut)
    checks = reduced.verify()
    for record in checks['head_complexes']:
        print('HEAD-Q', record, flush=True)
    coefficients = [[reduced.quotient(i, p)[0] for p in range(4)] for i in range(4)]
    assert coefficients == [[1, 4, 6, 4], [4, 15, 20, 10],
                            [10, 36, 45, 20], [20, 70, 84, 35]]
    print('Q-CERTIFIED reduction:', coefficients, flush=True)
    print('Q-CERTIFIED operator identities:', {k: v for k, v in checks.items()
                                               if k != 'head_complexes'}, flush=True)

    row = PathRow(cut.windows, 3, 4)
    assert row.dims == [1, 4, 10, 20, 35]
    assert verify_module_relations(cut, row, 1, add_scaled) == 84
    expected_terms = [[4, 40, 120, 140], [16, 150, 400, 350],
                      [40, 360, 900, 700], [80, 700, 1680, 1225]]
    expected_ext = [56, 84, 120, 165]
    for endpoint in range(4):
        dimensions, maps = reduced.complex(row, 1, endpoint)
        assert dimensions == expected_terms[endpoint]
        ranks = [modular_rank(matrix, dimensions[p + 1], 1009)
                 for p, matrix in enumerate(maps)]
        assert all(dimensions[p] == ([0] + ranks)[p] + ranks[p] for p in range(3)), (
            'modular lower ranks do not certify Q-purity', endpoint, dimensions, ranks)
        ext = [dimensions[p] - ([0] + ranks)[p] - (ranks + [0])[p] for p in range(4)]
        assert ext == [0, 0, 0, expected_ext[endpoint]]
        print(f'REDUCED-Q F^2 start=3 endpoint={endpoint}: '
              f'terms={dimensions}, ranks={ranks}, Ext={ext}; '
              f'{time.monotonic() - started:.2f}s', flush=True)
    print('SCOPE: reduced Ext presentation certified for arbitrary right B-modules '
          'of this rational cut; numerical second-iterate evaluation only for start=3. '
          'The remaining F^2(B) summands and the first impure iterate are unknown.',
          flush=True)


if __name__ == '__main__':
    main()
