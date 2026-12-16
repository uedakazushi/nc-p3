"""Check the two outcomes of the two-window theorem over QQ."""
from itertools import product

import sympy as sp

from finite_rank_recognition import evaluation_cubics, overlap_dimension, recognize, sparse
from verify_opposite_minor_spaces import pure_free
from verify_positive_rank_recognition import skew


def shifts(coefficients):
    result = sp.zeros(16, 16)
    for h, b, k in product(range(3), range(4), range(3)):
        for i, j in product(range(2), repeat=2):
            result[4*(h+i)+b, 4*(k+j)+2*i+j] = coefficients[12*h+3*b+k]
    return result


def check(tensor, expected, cubics):
    edges = []
    flat = tensor
    for _ in range(4):
        columns = flat.columnspace()
        assert len(columns) == 6
        edges.append([sparse(c) for c in columns])
        flat = sp.Matrix(16, 16, [flat[64*(i % 4)+i//4] for i in range(256)])
    assert flat == tensor
    dims = [overlap_dimension(edges, i) for i in range(4)]
    assert dims == expected
    ranks = [(evaluation_cubics(r).rank(), evaluation_cubics(r, True).rank())
             for r in edges]
    if cubics is not None:
        assert ranks == cubics
        for edge in edges[:2]:
            pure_free(edge)
    print("Overlaps", dims, "and cubic ranks", ranks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    sparse_core = [0]*36
    for b, pairs in enumerate([[(1, 1)], [(2, 1)], [(0, 0)], [(0, 2), (2, 0)]]):
        for h, k in pairs:
            sparse_core[12*h+3*b+k] = 1
    check(shifts(sparse_core), [4, 6, 9, 6], None)
    tensor = shifts([-1, -1, -2, 1, 0, 0, -1, 0, 0, 2, -2, 0,
                     0, 1, 0, -1, -2, -1, -1, -1, 0, 2, -2, 2,
                     0, 1, 0, -1, 2, -1, -2, 2, 0, 0, -2, 0])
    check(tensor, [4, 6, 9, 6], [(20, 20), (20, 20), (10, 20), (20, 10)])
    assert recognize(tensor) == "outside-X"
    check(skew([[1]*4 for _ in range(4)]), [4]*4, [(20, 20)]*4)
    print("PASS: sparse specialization, exceptional pair and commutative control")
