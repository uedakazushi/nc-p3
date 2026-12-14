"""Compare the two-axis linear test with conics and check all relevant differentials."""
from itertools import combinations_with_replacement, product

from finite_rank_recognition import (I, bisymmetric, bisymmetric_by_conics, reflection_ranks, sp)
from verify_finite_rank_recognition import binary_sample, change, nodal, symmetric_sample
from verify_finite_axis_forms import binary


def cross(w):
    # Restrict the 160 elementary U-symmetric tensors to the two kernels.
    left, right = (sp.Matrix.hstack(*x.nullspace()) for x in (w.T, w))
    rows = []
    for i, j in combinations_with_replacement(I, 2):
        for a, b in product(I, repeat=2):
            f = left[4*i+a, :].T*right[4*j+b, :]
            if i != j:
                f += left[4*j+a, :].T*right[4*i+b, :]
            rows.append(list(f))
    return sp.Matrix(rows).to_DM().rank()


def main():
    flip = [4*j+i for i, j in product(I, repeat=2)]
    for w, ranks, expected in [
            (symmetric_sample(), (0, 0), ["B"]),
            (nodal(3), (0, 0), ["B"]),
            (nodal(-2), (8, 8), ["B", "W"]),
            (binary_sample(False), (8, 6), []),
            (binary_sample(True), (6, 6), [])]:
        for q, pair in ((w, ranks), (w[flip, flip], ranks[::-1])):
            assert reflection_ranks(change(q)) == pair
            assert bisymmetric(change(q)) == bisymmetric_by_conics(q) == expected
        if ranks != (0, 0):
            assert cross(w) == cross(w[flip, flip]) == 99
        print("reflection", ranks, expected, flush=True)
    for lift in ([2,0,7,5, 1,2,11,2, 4,-4,2,7, 3,9,1,3, 0,7,4,1, 0,-1,0,4],
                 [2,3,0,5, 1,-4,0,2, 4,1,2,7, 3,1,1,3, 0,-9,4,0, 0,5,3,8]):
        assert cross(binary(sp.Matrix(6, 4, lift))) == 100
    print("single-axis binary tangent ranks 100,100")


if __name__ == "__main__":
    main()
