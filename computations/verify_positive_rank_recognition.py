"""Exact tests for the positive-dimensional branch and the all-edge API."""
from itertools import permutations

from finite_rank_recognition import (I, cubic_ideal_test, evaluation_cubics,
                                     point_fibers, rank_three_everywhere,
                                     recognize, reduction, sparse, sp)
from verify_finite_rank_recognition import binary_sample, change, symmetric_sample


def skew(q):
    w = sp.zeros(16)
    for i, j, k, l in permutations(I):
        a = (i, j, k, l)
        coefficient = sp.prod(-q[a[u]][a[v]] for u in I for v in range(u) if a[u] < a[v])
        w[4*i+j, 4*k+l] = coefficient
    return w


def singular_extension():
    # Cyclic xyz+y^3+z^3, alternating insertion of the fourth letter.
    w = sp.zeros(16)
    for word in ((0, 1, 2), (1, 2, 0), (2, 0, 1), (1, 1, 1), (2, 2, 2)):
        for v in I:
            i, j, k, l = word[:v]+(3,)+word[v:]
            w[4*i+j, 4*k+l] = (-1)**v
    return w


def compare(edge):
    assert len(reduction(edge, 16)[0]) == 10
    result = []
    for side in (False, True):
        matrix = evaluation_cubics(edge, side)
        assert (matrix.nrows(), matrix.ncols()) == (80, 20)
        passed = matrix.rank() == 20
        assert passed == rank_three_everywhere(edge, side) == cubic_ideal_test(matrix)
        result.append(passed)
    return result


def both_projections(w):
    edges = []
    for _ in I:
        edges.append([sparse(c) for c in w.columnspace()])
        w = sp.Matrix(16, 16, [w[64*(i % 4)+i//4] for i in range(256)])
    conditions = [compare(edge) for edge in edges]
    assert point_fibers(edges) == all(pair[0] for pair in conditions) == all(
        pair[1] for pair in conditions)
    return point_fibers(edges)


def main():
    # Quaternion multiplication is invertible at all nonzero real points.
    # The two extra rows leave its rank drop over C unchanged.
    x, y, z, t = sp.symbols('x y z t')
    h = sp.Matrix([[x, -y, -z, -t], [y, x, -t, z], [z, t, x, -y], [t, -z, y, x]])
    assert h.subs({x: 1, y: sp.I, z: 0, t: 0}).rank() == 2
    rows = [sparse(sp.Matrix([v.diff(c) for c in (x, y, z, t) for v in row]))
            for row in h.tolist()]
    assert not rank_three_everywhere(rows + rows[:2])
    # Independent rows retaining the same non-real obstruction.
    assert not compare(rows + [sparse(sp.eye(16)[:, i]) for i in (8, 12)])[0]
    # Convolution of two polynomials of degrees at most 3 and 2, plus a zero
    # column. One arbitrary edge need not pass on the other side.
    edge = [sparse(sp.Matrix([int(i+j == r and j < 3) for i in I for j in I]))
            for r in range(6)]
    assert compare(edge) == [True, False]
    print("PASS: independent quaternion extension, constant kernel, dependent rows")
    poly = skew([[1]*4 for _ in I])
    quantum = skew([[2, 3, 5, 7], [1, 1, 11, 13], [1, 1, 1, 17], [1]*4])
    bad = singular_extension()
    for name, w, result in [('zero', sp.zeros(16), 'outside-X'),
                            ('polynomial', poly, True), ('quantum', change(quantum), True),
                            ('degenerate', bad, False), ('degenerate moved', change(bad), False),
                            ('finite binary', binary_sample(False), False),
                            ('finite symmetric', symmetric_sample(), True)]:
        if name in ('polynomial', 'quantum', 'degenerate', 'degenerate moved'):
            assert recognize(w) == 'positive-dimensional'
        assert recognize(w, as_only=True) == result, name
        if result != 'outside-X':
            assert both_projections(w) == (not name.startswith('degenerate')), name
        print(name, result, flush=True)


if __name__ == '__main__':
    main()
