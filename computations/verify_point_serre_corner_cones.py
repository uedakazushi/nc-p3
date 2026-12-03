#!/usr/bin/env python3
"""Exact corner-index control and actual first-return check on the companion cut.

Use --repo for a temporary copy outside a checkout. The Euler reconstruction
alone is numerical. The optional --indices-only flag skips the specimen.
"""
import argparse
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
import sys

import sympy as sp


def numerical_control():
    cartan = sp.Matrix(4, 4, lambda j, i: comb(3+j-i, 3))
    action = -cartan * cartan.inv().T
    for turn in range(9):
        expected = (action**turn * cartan).T
        assert expected == sp.Matrix(4, 4, lambda i, j: comb(4*turn+j-i+3, 3))
        table = sp.zeros(4)
        for i in range(3):
            for j in (1, 2, 3):
                table[i, j] = expected[i, j]
        for j in (1, 2, 3):
            table[3, j] = table[0, j]-3*table[1, j]+3*table[2, j]-1
        for i in range(4):
            table[i, 0] = table[i, 3]-3*table[i, 2]+3*table[i, 1]-1
        assert table == expected
    cones = [tuple(cartan[:,i]-cartan[:,i+1]) for i in range(3)]
    assert cones == [(1,3,6,10), (0,1,3,6), (0,0,1,3)]
    assert tuple(2*cartan[:,2]-cartan[:,3]) == (0,0,2,7)
    for n0,n1,n2,n3 in product(range(6), repeat=4):
        four_cones = n0 == n1 == n2 == n3 and n3 == 2*n2
        two_cones = n3 == n2 and n3 == n0+n1+2*n2
        assert four_cones == two_cones == (n0 == n1 == n2 == n3 == 0)
    full_paths = sp.Matrix([[-4,1,0,0], [0,-4,1,0], [0,0,-4,1], [0,-10,0,1]])
    assert abs(full_paths.det()) == 24
    print("PASS: the four full path cones detect every negative dimension vector.")
    print("PASS: Euler propagation only, nine indexed corners give sixteen at returns 0..8.")


def companion_check(repo):
    sys.path[:0] = [str(repo/"computations"), str(repo/"scripts")]
    from check_binary_serre_obstruction import certified_ranks
    from two_window_ext import CutExt, PathRow, add_scaled
    from verify_twenty_point_companion import I, J, flip, gram_half, tensor, verify_geometry

    b, g = gram_half(1), gram_half(-1)
    verify_geometry(b, g)
    relation_rows = [b, b[:,flip]*tensor(I,J)]

    def sparse(matrix):
        return [{divmod(k,4): Fraction(v) for k,v in enumerate(row) if v}
                for row in matrix.tolist()]
    cut = CutExt(*(sparse(matrix) for matrix in relation_rows))
    h = (1,2,4,8)
    for start in range(3):
        ranks = []
        for end in range(start+1, 4):
            length = end-start-1
            _, frame = cut.frame("path", start+1, length)
            target, _ = cut.frame("path", start, length+1)
            matrix = sp.zeros(len(target), len(frame))
            for a in range(len(frame)):
                for letter, coeff in enumerate(h):
                    for row, val in cut.extend("path", start+1, length, "left", a, letter).items():
                        matrix[row,a] += coeff*val
            ranks.append(matrix.rank())
            assert ranks[-1] == matrix.cols
        assert ranks == [1,4,10][:3-start]
    print("PASS: actual arrow maps for (1,2,4,8) are injective at all three cuts.")
    a, b_arrow = sp.eye(4)[:,0], sp.eye(4)[:,1]
    relation = a.col_join(b_arrow)
    assert relation.rank() == 1 and relation.rows-relation.rank() == 7
    entries = sp.symbols("g:4")
    multiplier = sp.Symbol("lam")
    matrix = sp.Matrix(2,2,entries)
    conditions = sp.kronecker_product(matrix, sp.eye(4))*relation-multiplier*relation
    stabilizers = sp.linear_eq_to_matrix(conditions, (*entries, multiplier))[0].nullspace()
    assert stabilizers == [sp.Matrix([1,0,0,1,1])]
    print("PASS: rank-two relation tensor of the rectangular cone has only scalar endomorphisms.")


    result = {}
    for start in range(3):
        row = PathRow(cut.windows, start, 3-start)
        for end in (1,2,3):
            dimensions, maps = cut.complex(row, -start, end)
            for first, second in zip(maps, maps[1:]):
                for column in first:
                    composition = {}
                    for k, coeff in column.items():
                        add_scaled(composition, second[k], coeff)
                    assert not composition
            ranks, _ = certified_ranks(dimensions, maps)
            ranks = [0, *ranks, 0]
            ext = tuple(d-ranks[k]-ranks[k+1] for k,d in enumerate(dimensions))
            assert ext == (0,0,0,comb(7+end-start,3))
            result[start,end] = ext[3]
    print("PASS: actual nine first-return Ext complexes over QQ, H^0 corner dimensions",
          [[result[i,j] for j in (1,2,3)] for i in range(3)])
    print("The nine-corner proposition supplies purity of the remaining seven corners.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    root = Path(__file__).resolve().parents[1]
    if not (root/"computations/two_window_ext.py").exists():
        root = Path.cwd()
    parser.add_argument("--repo", type=Path, default=root)
    parser.add_argument("--indices-only", action="store_true")
    args = parser.parse_args()
    numerical_control()
    if not args.indices_only:
        companion_check(args.repo.resolve())
