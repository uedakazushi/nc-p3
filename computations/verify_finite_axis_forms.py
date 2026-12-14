"""Exact one-axis tests, both orientations, and recovery of the compressed plane."""
from itertools import combinations, product

from finite_rank_recognition import I, axis, axis_form, axis_ranks, recognize, sp
from verify_finite_rank_recognition import change
from verify_single_edge_instanton_extension import companion, edge


def binary(lift):
    # F_L in increasing powers of the second variable.
    plucker = sp.zeros(9, 6)
    for k, (i, j) in enumerate(combinations(I, 2)):
        for h in range(6):
            plucker[h+i, k] += lift[h, j]
            plucker[h+j, k] -= lift[h, i]
    octavics = sp.Matrix.hstack(*plucker.T.nullspace())
    assert octavics.shape == (9, 4)
    hankels = [sp.Matrix(6, 4, lambda i, j: octavics[i+j, h]) for h in I]
    maps = [sp.eye(6)[:, k:k+4] for k in range(3)] + [lift]
    return sp.Matrix(16, 16, lambda u, v: (maps[u%4][:, u//4].T*hankels[v%4][:, v//4])[0])


def check(w, rho, ranks):
    cut = sp.Matrix(16, 16, lambda i, j: w[4*(i//4)+j//4, 4*(i%4)+j%4])
    assert cut.to_DM().rank() == rho
    assert axis(w, 0) is not None and axis(w, 1) is None
    assert axis_ranks(w, 0) == ranks
    if ranks[0] == 6:
        t = axis_form(w)
        # Image equals the *whole* binary multiplication kernel in U* tensor P2.
        assert t.T == -t and t*w == sp.zeros(16)
        assert t[3::4, :] == sp.zeros(4, 16)
        mult = sp.Matrix(6, 16, lambda h, i: int(i%4 != 3 and i//4+i%4 == h))
        assert mult.rank() == 6 and mult*t == sp.zeros(6, 16)
    flip = [4*j+i for i, j in product(I, repeat=2)]
    transformed = change(w.T[flip, flip])
    assert axis(transformed, 0) is None and axis(transformed, 1) is not None
    assert axis_ranks(transformed, 1) == ranks[::-1]
    expected = ["W"] if ranks == (10, 10) else []
    assert recognize(w) == expected
    assert recognize(transformed, as_only=True) == bool(expected)
    print(rho, ranks, expected, flush=True)


def main():
    check(binary(sp.Matrix(6, 4, [2,0,7,5, 1,2,11,2, 4,-4,2,7, 3,9,1,3, 0,7,4,1, 0,-1,0,4])),
          10, (6, 10))
    check(binary(sp.Matrix(6, 4, [2,3,0,5, 1,-4,0,2, 4,1,2,7, 3,1,1,3, 0,-9,4,0, 0,5,3,8])),
          9, (6, 8))
    check(companion(edge())[0], 10, (10, 10))


if __name__ == "__main__":
    main()
