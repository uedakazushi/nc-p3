"""Diagonal Clifford identities, residue representatives and linear syzygies."""
from itertools import product

import sympy as sp

from derived_clifford import (
    X, clifford_product, cone_equations, linear_syzygies, residue_on_cubic, volume_matrix,
)


def main():
    values = a, b, c, d = sp.symbols("a b c d")
    table = {(i, j): clifford_product(i, j, values)
             for i, j in product(range(16), repeat=2)}
    for i, j, k in product(range(16), repeat=3):
        u, left = table[i, j]
        v, right = table[j, k]
        assert u*table[left, k][0] == v*table[i, right][0]
        assert table[left, k][1] == table[i, right][1]
    assert table[15, 15] == (a*b*c*d, 0)
    for i in range(16):
        assert table[15, i][0] == (-1)**i.bit_count()*table[i, 15][0]
    assert table[3, 3] == (-a*b, 0) and table[5, 5] == (-a*c, 0)
    assert table[3, 5][0] == -table[5, 3][0]
    matrix = volume_matrix(values)
    assert matrix == matrix.T and matrix**2 == sp.eye(8)
    print("4096 products checked. Volume square, parity, quaternion and perfect pairing.")
    assert len(cone_equations()) == 20
    for quad in ({(0, 0): 1, (4, 4): 1, (7, 7): 1, (9, 9): 1},
                 {(1, 8): 1}, {(0, 0): 1}):
        count, pivots = linear_syzygies(quad)
        assert count == 64 and pivots == tuple(range(20))
    print("64 linear syzygies, contractions span precisely the 20 cone equations (3 examples).")
    for t in (-7, -1, 2, 3, 9):
        residues = [residue_on_cubic(t, root) for root in (0, 1, t)]
        assert residues == [X, X-1, X-t]
    print("15 residue representatives on the five plane cubics.")


if __name__ == "__main__":
    main()
