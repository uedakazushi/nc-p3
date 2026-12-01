#!/usr/bin/env python3
"""Check universal Betti numbers and a strict limit of the head criterion.

2026-12-02 / v1. The general implication from first Serre purity to
linear injective resolutions is proved in sections/head_linear_resolutions.tex;
this finite computation is not a proof of that implication.

The Boolean finite-Frobenius boundary tensor_at(0) passes all 16 head
concentration tests, but its first Serre iterate is not pure. We compute
one nonzero low Ext component over Q, including all differential products.
This is the original, unreversed CutExt(*windows[:2]) convention used by
computations/verify_two_window_ext.py, not the reversed binary convention.

    python3 scripts/check_head_linear_resolutions.py
"""

from pathlib import Path
import sys

import sympy as sp


def main():
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / 'computations'))
    from frobenius_tensor import reconstructed_windows
    from head_reduced_ext import HeadReducedExt
    from two_window_ext import CutExt, PathRow, add_scaled
    from verify_nonkoszul_boundary import tensor_at
    from verify_quartic_obstruction import exact_rank

    cartan = sp.Matrix([[1, 0, 0, 0], [4, 1, 0, 0],
                        [10, 4, 1, 0], [20, 10, 4, 1]])
    signs = sp.diag(1, -1, 1, -1)
    expected = [[1, 4, 6, 4], [4, 15, 20, 10],
                [10, 36, 45, 20], [20, 70, 84, 35]]
    betti = (signs * cartan.inv() * cartan.T).T
    assert betti == sp.Matrix(expected)
    for vertex in range(4):
        assert cartan * signs * betti.row(vertex).T == cartan.T[:, vertex]
    print('Q-CERTIFIED Cartan/Betti identities:', expected, flush=True)

    windows = reconstructed_windows(tensor_at(0))
    cut = CutExt(*windows[:2])
    reduced = HeadReducedExt(cut)
    checks = reduced.verify()
    assert len(checks['head_complexes']) == 16
    assert all(not any(row['cohomology'][:-1]) for row in checks['head_complexes'])
    coefficients = [[reduced.quotient(i, p)[0] for p in range(4)] for i in range(4)]
    assert coefficients == expected
    assert checks['boundary_projections'] == 165
    assert checks['tail_intertwining'] == 1540
    assert checks['quadratic_tail_identities'] == 22
    print('Q-CERTIFIED Boolean: 16 concentrated head complexes; '
          '165 boundary, 1540 tail, 22 quadratic identities.', flush=True)

    # M=e_0B is constructed from the cut itself, so no prior Serre purity
    # or identification of higher ordinary path rows is used here.
    row = PathRow(cut.windows, 0, 3)
    assert row.dims == [1, 4, 10, 20]
    dimensions, maps = reduced.complex(row, 0, 1)
    assert dimensions == [4, 60, 200, 200]
    for first, second in zip(maps, maps[1:]):
        for column in first:
            composition = {}
            for index, value in column.items():
                add_scaled(composition, second[index], value)
            assert not composition
    ranks = [exact_rank(matrix) for matrix in maps]
    assert ranks == [4, 56, 137]
    ext = [dimensions[p] - ([0] + ranks)[p] - (ranks + [0])[p] for p in range(4)]
    assert ext == [0, 0, 7, 63]
    print(f'Q-CERTIFIED Boolean Ext(DB,e_0B)e_1: terms={dimensions}, '
          f'ranks={ranks}, Ext={ext}', flush=True)
    print('SCOPE: Cartan identities and strict nonconverse checked over Q. '
          'Head concentration alone does not imply first-iterate purity or AS regularity. '
          'The Boolean tensor and its finite-Frobenius status are existing inputs; '
          'this script does not recompute the full tensor geometry.', flush=True)


if __name__ == '__main__':
    main()
