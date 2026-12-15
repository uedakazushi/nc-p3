"""Seven-degree sections and the four-step obstruction, over QQ."""
from itertools import combinations, product

from edge_shift_rank import I, classify, four_edges, identity, quotient, sp
from finite_rank_recognition import maximal_minors, minor_cokernel, monomials, recognize
from verify_edge_syzygy_ranks import graph_edges, quintic, septic
from verify_finite_rank_recognition import binary_sample, change
from verify_positive_rank_recognition import skew


def symmetric_sample():
    # Inverse system of X_i^2 + 2 X_{i+1} X_{i+2} (cyclic indices).
    q = sp.zeros(40, 35)
    pos = {word: k for k, word in enumerate(monomials(4))}
    for i in I:
        for k, m in enumerate(monomials(2)):
            q[10*i+k, pos[tuple(sorted((i, i)+m))]] = 1
            q[10*i+k, pos[tuple(sorted(((i+1) % 4, (i+2) % 4)+m))]] = 2
    f, = q.nullspace()
    w = sp.Matrix(16, 16, [f[pos[tuple(sorted(a))]] for a in product(I, repeat=4)])
    assert recognize(w) == ["B"]
    return w


def standard_window(r0, r1, r2):
    def matrix(rows):
        return sp.Matrix.hstack(*rows)
    middle = matrix(matrix(r1).T.nullspace()).T
    pair = sp.kronecker_product(matrix(r0), matrix(r2))
    constraints = sp.kronecker_product(sp.eye(4), middle, sp.eye(4))*pair
    v, = constraints.nullspace()
    result = (pair*v).reshape(16, 16)
    assert recognize(result, as_only=True) is True
    return result


def comm(i, j):
    return sp.eye(16)[:, 4*i+j] - sp.eye(16)[:, 4*j+i]


def thick_plane():
    # Central z and t, xy-yx=t^2. The reduced point scheme is t=0.
    rows = [comm(i, j) for i, j in combinations(I, 2)]
    rows[0] -= sp.eye(16)[:, 15]
    return standard_window(rows, rows, rows)


def smooth():
    def rows(m):
        return [comm(i, j) for i in (0, 1) for j in (2, 3)] + [
            sp.Matrix([int(i+j == 1 or i+j == 5) for i in I for j in I]),
            comm(2, 3)-m*comm(0, 1)]
    return standard_window(rows(2), rows(-2), rows(2))


def check_dimensions(edge, expected):
    for rev in (False, True):
        if rev:
            edge = [{4*(k % 4)+k//4: v for k, v in row.items()} for row in edge]
        assert minor_cokernel(maximal_minors(edge), 7) == expected
        for a in (1, 2, 3):
            assert len(quotient(edge, a, 7-a)[1]) == expected


def main():
    assert __debug__
    assert classify(sp.zeros(16)) == "outside-X"
    assert classify(binary_sample(False)) == "non-AS"
    examples = [(symmetric_sample(), "W-or-B", 20),
                (thick_plane(), "other-AS", 70),
                (smooth(), "other-AS", 64)]
    for a, tag, expected in [(1, "polynomial", 120), (-1, "W-or-B", 40),
                             (2, "other-AS", 40)]:
        examples.append((skew([[1]*4, [1, 1, a, a], [1, 1, 1, a], [1]*4]), tag, expected))
    for w, tag, expected in examples:
        edges = four_edges(w)
        check_dimensions(edges[1], expected)
        assert identity(edges) == (tag != "other-AS"), (tag, expected)
        assert classify(change(w)) == tag, (tag, expected)
        print("PASS", tag, expected, flush=True)
    for d in range(1, 5):
        check_dimensions(graph_edges(d), 19+3*d+int(d == 4))
    check_dimensions(quintic(), 35)
    check_dimensions(septic(), 45)
    print("PASS: all eight bidegrees of total degree seven, degrees 1 to 7")


if __name__ == "__main__":
    main()
