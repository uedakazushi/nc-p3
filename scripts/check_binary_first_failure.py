#!/usr/bin/env python3
"""Verify m*=2 and minimum failing path degree 7 from the rational input.

2026-12-02 / v1.

    python scripts/check_binary_first_failure.py

This single command reconstructs the tensor, cut and head quotients,
checks every component of F(B), and then checks the three components of
F^2(B) of path degree less than seven. For the failure at (start,
endpoint)=(2,1), it reuses check_binary_rank_gap.verify_certificate and
the existing primitive-integer kernel certificate. No second certificate
or alternative Ext implementation is introduced. Certificate regeneration
remains available through check_binary_rank_gap.py --search.

Modular ranks are only lower bounds over Q. The exact complex identities
give matching upper bounds for the pure components; the failing component
uses an exact rational zero product and a certified non-boundary cycle.
Other components of F^2(B) and all later iterates are outside this command's
scope. In particular, no ordinary path row after failure is interpreted
as a pure derived iterate.
"""

import json
import math
from pathlib import Path
import sys
import time

import sympy as sp

from check_binary_serre_obstruction import binary_tensor
from check_binary_second_serre import modular_rank, verify_module_relations
from check_binary_rank_gap import verify_certificate

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'computations'))
from frobenius_tensor import flatten, reconstructed_windows
from two_window_ext import CutExt, PathRow, add_scaled
from head_reduced_ext import HeadReducedExt


def pure_component(reduced, row, offset, endpoint, expected_last, label):
    dimensions, maps = reduced.complex(row, offset, endpoint)
    ranks = [modular_rank(matrix, dimensions[p + 1], 1009)
             for p, matrix in enumerate(maps)]
    # The head and module identities make this a cochain complex over Q.
    # Saturation proves Q ranks; deficient modular ranks are not verdicts.
    assert all(dimensions[p] == ([0] + ranks)[p] + ranks[p] for p in range(3)), (
        'modular lower bounds do not certify purity', label, dimensions, ranks)
    ext = [dimensions[p] - ([0] + ranks)[p] - (ranks + [0])[p] for p in range(4)]
    assert ext == [0, 0, 0, expected_last]
    print(f'Q-PURE {label}: terms={dimensions}, ranks={ranks}, Ext={ext}', flush=True)


def main():
    started = time.monotonic()
    tensor = binary_tensor()
    assert [flatten(tensor, pair) for pair in
            ((0, 1), (1, 2), (2, 3), (3, 0))] == [6] * 4
    assert flatten(tensor, (0, 2)) == 10
    windows = reconstructed_windows(tensor)
    reverse = lambda window: [{(b, a): value for (a, b), value in relation.items()}
                               for relation in window]
    cut = CutExt(reverse(windows[1]), reverse(windows[0]))
    reduced = HeadReducedExt(cut)
    reduced.verify()
    coefficients = sp.Matrix([[reduced.quotient(i, p)[0] for p in range(4)]
                              for i in range(4)])
    cartan = sp.Matrix(4, 4, lambda t, s:
                       math.comb(t - s + 3, 3) if t >= s else 0)
    assert coefficients.T == sp.diag(1, -1, 1, -1) * cartan.inv() * cartan.T
    assert coefficients.tolist() == [[1, 4, 6, 4], [4, 15, 20, 10],
                                      [10, 36, 45, 20], [20, 70, 84, 35]]
    print('Q-HEAD: all sixteen complexes and tail identities verified; '
          'Q dimensions agree with the Cartan formula.', flush=True)

    # Recheck the prior purity required before using ordinary path rows
    # as the input modules for the second derived iterate.
    for start in range(4):
        row = PathRow(cut.windows, start, 3 - start)
        verify_module_relations(cut, row, -start, add_scaled)
        for endpoint in range(4):
            degree = 4 + endpoint - start
            pure_component(reduced, row, -start, endpoint,
                           math.comb(degree + 3, 3),
                           f'F^1 start={start} endpoint={endpoint} degree={degree}')
    print('Q-PURE F(B): all sixteen components verified.', flush=True)

    rows = {}
    for start, endpoint in ((3, 0), (3, 1), (2, 0)):
        if start not in rows:
            rows[start] = PathRow(cut.windows, start, 7 - start)
            assert rows[start].dims == {3: [1, 4, 10, 20, 35],
                                        2: [1, 4, 10, 20, 35, 56]}[start]
            count = verify_module_relations(cut, rows[start], 4 - start, add_scaled)
            assert count == {3: 84, 2: 180}[start]
        degree = 8 + endpoint - start
        pure_component(reduced, rows[start], 4 - start, endpoint,
                       math.comb(degree + 3, 3),
                       f'F^2 start={start} endpoint={endpoint} degree={degree}')
    dimensions, maps = reduced.complex(rows[2], 2, 1)
    certificate = json.loads((ROOT / 'research/certificates/'
                              'binary_serre_s2_e1_kernel.json').read_text())
    verify_certificate(dimensions, maps, certificate)
    print('PROVED: first impure iterate m*=2; minimum failing path degree=7; '
          'Ext^2_B(DB,F(e_2 B))e_1 has dimension 1 over Q.', flush=True)
    print(f'Elapsed {time.monotonic() - started:.2f}s. SCOPE: fixed rational '
          'binary specimen; no later derived iterate or new AS branch certified.', flush=True)


if __name__ == '__main__':
    main()
