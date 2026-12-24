"""Eight possible forgetful maps of each split surface in the Poisson quotient."""

from collections import Counter
from itertools import combinations

import sympy as sp

from interpolation_pencil import evaluate
from pointed_kernel import coefficients, rank


roots = (None, (-5, 0), (0, 0), (5, 0))


def missing(E, z, i):
    """Evaluate the two-dimensional interpolation kernel at the omitted mark."""
    N = E.rows
    assert N == 2*E.cols
    J = [j for j in range(N) if j != i]
    if len(z) != len(J):
        raise ValueError('Expected all but one value')
    B = E[J, :]
    K = B.row_join(-sp.diag(*z)*B).nullspace()
    if len(K) != 2:
        raise ValueError('The interpolation kernel must have dimension two')
    w = sp.Matrix.hstack(*K)
    f = sp.diag(E[i, :], E[i, :])*w
    assert f.rank() == 1
    for j in range(f.cols):
        if f[1, j]:
            return f[0, j]/f[1, j]
    raise ValueError('Use a different target chart')


def project(E, i):
    """Projection from a point of the elliptic quartic, followed by a plane pencil."""
    J = [j for j in range(E.rows) if i != j]
    V = sp.Matrix.hstack(*E[i, :].nullspace())
    plane = E[J, :]*V
    num = plane*sp.Matrix([2, 3, 7])
    den = plane*sp.Matrix([5, 11, 13])
    vals = [a/b for a, b in zip(num, den)]
    assert all(y.is_Rational for y in vals)
    values = vals[:i]+[missing(E, vals, i)]+vals[i:]
    assert max(Counter(values).values()) < E.cols
    assert E.row_join(-sp.diag(*values)*E).rank() == E.rows-2
    return values


def partitions(E):
    blocks = [a for a in combinations(range(8), 4) if E[list(a), :].det() == 0]
    directions = []
    for i in range(8):
        J = [j for j in range(8) if i != j]
        P = E[J, :]*sp.Matrix.hstack(*E[i, :].nullspace())
        n = 0
        for I in combinations(range(7), 3):
            triple = P[list(I), :].det() == 0
            assert triple == (tuple(sorted([i]+[J[k] for k in I])) in blocks)
            n += int(triple)
        Q = sp.Matrix([[x*x, x*y, x*z, y*y, y*z, z*z] for x, y, z in P.tolist()])
        assert all(Q[list(I), :].det() for I in combinations(range(7), 6))
        directions.append(n)
    assert set(directions) == {len(blocks)//2}
    return directions[0]


def split_test(q):
    E = sp.Matrix(evaluate(4, q))
    z = project(E, 7)
    for i in range(8):
        assert missing(E, z[:i]+z[i+1:], i) == z[i]
    return rank(coefficients(4), z), partitions(E)


def transpose(E, z):
    """The other ruling of the same smooth member of the net."""
    F = E.row_join(-sp.diag(*z)*E)
    M = sp.Matrix.hstack(*F.nullspace())
    A = sp.Matrix.vstack(M[:4, :].T, M[4:, :].T)
    assert A.rank() == 4
    images = E*A.T
    kernel = []
    for a, b, c, d in images.tolist():
        assert a*d == b*c
        kernel.append((b, -a) if a or b else (d, -c))
    for m in range(len(kernel)+1):
        if all(x+m*y for x, y in kernel):
            return [y/(x+m*y) for x, y in kernel]
    raise AssertionError('No chart for a finite set')


def same_config(z, w):
    return sp.Matrix([[x*y, x, y, 1] for x, y in zip(z, w)]).rank() == 3


def main():
    for q in roots:
        print('root, rank, nodes', q, *split_test(q))
    print('triple count and degrees', list(all_changes()))


def exchanges(triples):
    """Compare all 8x8 changes, with roots of effective triples included."""
    ids = set(range(8))
    pairs = [(set(t) | {7}, ids-(set(t) | {7})) for t in triples]
    metric = sp.diag(1, *([-1]*7))
    basis = sp.eye(8)
    h = basis[:, 0]
    matrices = {}
    degrees = set()

    def reflection(root):
        assert (root.T*metric*root)[0] == -2
        return sp.eye(8)+root*root.T*metric

    for i in range(8):
        old = sorted(ids-{i})
        E = {a: basis[:, k] for k, a in enumerate(old, 1)}
        T = [(a if i in a else b)-{i} for a, b in pairs]
        R = [(t, h-sum((E[x] for x in t), sp.zeros(8, 1))) for t in T]
        for j in old:
            J = ids-{i, j}
            w = reflection(2*h-sum((E[k] for k in J), sp.zeros(8, 1)))
            t = 0
            for S, root in R:
                if j not in S:
                    w = reflection(root)*w
                    t += 1
            new = [E[j if k == i else k] for k in sorted(ids-{j})]
            M = w*sp.Matrix.hstack(h, *new)
            assert M.T*metric*M == metric
            assert M*sp.Matrix([-3]+[1]*7) == sp.Matrix([-3]+[1]*7)
            assert M[0, 0] == 5-t and M[:, 0].dot(E[j]) == 0
            matrices[i, j] = M
            degrees.add(int(M[0, 0]))
    for i in ids:
        for j in ids-{i}:
            assert matrices[i, j]*matrices[j, i] == basis
            for k in ids-{i, j}:
                assert matrices[i, j]*matrices[j, k] == matrices[i, k]
    return sorted(degrees)


def all_changes():
    from crossratio_plane import configurations
    for points in configurations():
        triples = [t for t in combinations(range(7), 3)
                   if not sp.Matrix([points[i] for i in t]).det()]
        yield len(triples), exchanges(triples)


if __name__ == '__main__':
    main()
