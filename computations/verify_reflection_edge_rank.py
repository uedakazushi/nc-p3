"""Exact examples for both recognition and the transverse quadratic form."""
from itertools import combinations, product

from reflection_edge_rank import I, alternation, kernel_matrix, reflection, sp
from verify_edge_shift_rank import skew, smooth, thick_plane
from verify_finite_rank_recognition import (binary_sample, change, nodal,
                                             symmetric_sample, walsh_sample)
from finite_rank_recognition import recognize


def differential(rows, h, singular):
    cols = []
    for i, j in product(range(6), range(16)):
        m = rows[i, :].T*sp.eye(16)[j, :]
        cols.append(alternation(m+m.T))
    derivative = sp.Matrix.hstack(*cols).to_DM().to_field()
    assert derivative.rank() == (35 if singular else 36)
    if singular:
        dep = derivative.transpose().nullspace().to_Matrix()
        assert dep.rows == 1
        form = sp.zeros(16)
        pairs = list(combinations(I, 2))
        for value, ((i, k), (j, l)) in zip(dep, product(pairs, repeat=2)):
            form[4*i+j, 4*k+l] += value
            form[4*i+l, 4*k+j] -= value
        tangent = derivative.nullspace()
        quadric = sp.kronecker_product(h.inv(), form+form.T).to_DM().to_field()
        assert (tangent*quadric*tangent.transpose()).rank() == 6


def main():
    assert __debug__
    sign = skew([[1]*4, [1, 1, -1, -1], [1, 1, 1, -1], [1]*4])
    for name, w, tag, rank in [
            ("finite CI", symmetric_sample(), "B-singular", 20),
            ("six lines", sign, "B-singular", 20),
            ("nodal", nodal(3), "B-smooth", 20),
            ("intersection", nodal(-2), "B-smooth-in-W", 20),
            ("binary", binary_sample(False), None, 20),
            ("Walsh", walsh_sample(), None, 21),
            ("plane", thick_plane(), None, 21),
            ("smooth quadric", smooth(), None, 21)]:
        rows = sp.Matrix.hstack(*change(w).columnspace()).T.as_mutable()
        rows[1, :] += 3*rows[0, :]
        assert kernel_matrix(rows)[0] == rank
        label, t = reflection(rows)
        assert label == tag
        if tag:
            assert recognize(t, as_only=True) is True
            assert sp.Matrix.vstack(rows, t).rank() == 6
            differential(rows, kernel_matrix(rows)[1], tag == "B-singular")
        else:
            assert t is None
        print("PASS", name, rank, label, flush=True)
    # Six independent pure squares, obstructing Frobenius at a finite graph.
    rows = sp.Matrix(6, 16, lambda i, j: (i+1)**(j//4+j % 4))
    assert kernel_matrix(rows)[0] <= 15 and reflection(rows) == (None, None)
    print("PASS pure squares")


if __name__ == "__main__":
    main()
