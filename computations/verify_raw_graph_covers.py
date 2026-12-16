"""Path dimensions for the product example and all subsets of the 16 tests."""

from collections import Counter

import sympy as sp

from finite_rank_recognition import sparse
from verify_opposite_graph_products import pencil
from verify_window_scroll import paths


def example():
    base, change = pencil()
    w = base + change
    flat = sp.Matrix(
        16, 16, lambda ij, kl: w[4 * (ij // 4) + kl % 4, 4 * (ij % 4) + kl // 4]
    )
    edges = []
    images = []
    for _ in range(4):
        cols = flat.columnspace()
        assert len(cols) == 6
        images.append(sp.Matrix.hstack(*cols))
        edges.append([sparse(c) for c in cols])
        flat = sp.Matrix(16, 16, [flat[64 * (i % 4) + i // 4] for i in range(256)])
    dims = [paths(edges, i)[:6] for i in range(4)]
    assert dims == [[1, 4, 10, 20, 35, n] for n in (60, 56, 56, 60)]
    print("Product paths", dims)
    # Quotient B and C by the annihilators of the two projective lines.
    b = sp.eye(4)[2:, :]
    c = sp.eye(4)[:2, :]
    I, T = sp.eye(4), sp.eye(2)
    J0 = sp.kronecker_product(I, b) * images[0]
    J2 = sp.kronecker_product(c, I) * images[2]
    R3 = images[3]
    assert J0.rank() == J2.rank() == 3
    assert (sp.kronecker_product(b, c) * images[1]).is_zero_matrix
    kron = sp.kronecker_product
    left = kron(J2, I).row_join(kron(T, R3))
    right = kron(R3, T).row_join(kron(I, J0))
    block = kron(left, T).row_join(kron(T, I, J0))
    counts = [m.rows - m.rank() for m in (left, right, block)]
    assert counts == [10, 10, 10]
    print("Quotient dimensions", counts)


def covers():
    # Bits 2i and 2i+1 are f_i and b_(i+1). The other two groups
    # are path dimensions in degrees three and four in start order.
    sufficient = set()
    for mask in range(1 << 16):
        if any(not (mask & ((1 << i) | (1 << ((i + 1) % 8)))) for i in range(8)):
            continue
        for j in range(4):
            failed = (
                (1 << ((2 * j - 1) % 8))
                | (1 << ((2 * j + 4) % 8))
                | (0xFF00 ^ (1 << (8 + j)))
            )
            if not (mask & failed):
                break
        else:
            sufficient.add(mask)
    minimal = Counter(
        m.bit_count()
        for m in sufficient
        if all((m & ~(1 << j)) not in sufficient for j in range(16) if m & (1 << j))
    )
    assert len(sufficient) == 12008 and minimal == {4: 2, 6: 60}
    assert sum(m < 256 for m in sufficient) == 35
    assert len({m % 256 for m in sufficient}) == 47
    print("65536 subsets, 12008 sufficient, 35 without paths, 62 minimal")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    example()
    covers()
