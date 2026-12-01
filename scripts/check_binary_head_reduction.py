#!/usr/bin/env python3
"""Certify and evaluate the small head reduction for the binary specimen.

2026-12-02 / v2. This verifies the head complexes, quotient projections,
tail descent, and the module-independent quadratic identities over Q.
It then checks one second Serre row, with start=2 or 3, using the resulting
smaller complex. The separately established purity of all F(B) components
licenses these ordinary path inputs. A modular rank deficiency is reported
as inconclusive over Q, never as a characteristic-zero obstruction.

    python scripts/check_binary_head_reduction.py
    python scripts/check_binary_head_reduction.py --start 2
"""

import argparse
from math import comb
from pathlib import Path
import sys
import time

from check_binary_serre_obstruction import binary_tensor
from check_binary_second_serre import modular_rank, verify_module_relations


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--start', type=int, choices=(2, 3), default=3)
    args = parser.parse_args()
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

    offset = 4 - args.start
    length = 7 - args.start
    print(f'BUILD rational input: start={args.start}, offset={offset}, '
          f'maximum path degree={length}.', flush=True)
    row = PathRow(cut.windows, args.start, length)
    assert row.dims == [comb(d + 3, 3) for d in range(length + 1)]
    relation_checks = verify_module_relations(cut, row, offset, add_scaled)
    assert relation_checks == 6 * sum(row.dimension(offset + a) for a in (0, 1))
    print(f'Q-CERTIFIED input module: dimensions={row.dims[offset:offset + 4]}, '
          f'{relation_checks} basis relation checks; '
          f'{time.monotonic() - started:.2f}s', flush=True)
    expected_terms = [[coefficients[i][p] * row.dimension(offset + p)
                       for p in range(4)] for i in range(4)]
    expected_ext = [comb(8 + endpoint - args.start + 3, 3) for endpoint in range(4)]
    for endpoint in range(4):
        dimensions, maps = reduced.complex(row, offset, endpoint)
        assert dimensions == expected_terms[endpoint]
        print(f'CHECK F^2 start={args.start} endpoint={endpoint}: terms={dimensions}.',
              flush=True)
        ranks = [modular_rank(matrix, dimensions[p + 1], 1009)
                 for p, matrix in enumerate(maps)]
        if not all(dimensions[p] == ([0] + ranks)[p] + ranks[p] for p in range(3)):
            print(f'INCONCLUSIVE over Q: start={args.start}, endpoint={endpoint}, '
                  f'terms={dimensions}, modular lower ranks={ranks}. '
                  'These bounds do not certify purity; no Q-obstruction inferred.', flush=True)
            if args.start == 2 and endpoint == 1:
                print('The exact rank-upper certificate for this component is checked '
                      'separately by python scripts/check_binary_rank_gap.py.', flush=True)
            return 2
        ext = [dimensions[p] - ([0] + ranks)[p] - (ranks + [0])[p] for p in range(4)]
        assert ext == [0, 0, 0, expected_ext[endpoint]]
        print(f'REDUCED-Q F^2 start={args.start} endpoint={endpoint}: '
              f'terms={dimensions}, ranks={ranks}, Ext={ext}; '
              f'{time.monotonic() - started:.2f}s', flush=True)
    print('SCOPE: reduced Ext presentation certified for arbitrary right B-modules '
          f'of this rational cut; this run evaluates only second-iterate start={args.start}. '
          'No purity claim for the whole F^2(B), or any later iterate.',
          flush=True)


if __name__ == '__main__':
    sys.exit(main())
