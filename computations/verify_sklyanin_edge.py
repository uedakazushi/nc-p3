"""Check pure-square recognition, vertex ranks and the intrinsic bidegree equation."""
from collections import Counter
from itertools import permutations

from sympy import Matrix, Rational, eye, factor, kronecker_product, symbols

from sklyanin_edge import I, Outside, recognize
from verify_sklyanin_pencils import T, graph_matrix, neg_point, rational_edge


def standard(a=2, b=3, c=Rational(-5, 7)):
    m = eye(16)
    rows = []
    for (i, j, k), h in zip(((1, 2, 3), (2, 3, 1), (3, 1, 2)), (a, b, c)):
        rows += [m[i, :]-m[4*i, :]-h*(m[4*j+k, :]+m[4*k+j, :]),
                 m[4*j+k, :]-m[4*k+j, :]-m[i, :]-m[4*i, :]]
    return Matrix.vstack(*rows)


def matches(r, data, exceptional):
    graph = data.graph
    counts = Counter()
    edges = []
    for p in permutations(I):
        restriction = graph[:, [4*i+p[i] for i in I]]
        rank = restriction.rank()
        counts[rank] += 1
        if rank == 2:
            kernel = Matrix.hstack(*restriction.T.nullspace()).T*graph
            edges.append(kernel)
    assert counts == ({2: 4, 3: 6, 4: 14} if exceptional else {2: 4, 4: 20})
    assert r.col_join(edges[0]).rank() == 6
    diagonal_count = 0
    for s in edges[1:]:
        try:
            other = recognize(s)
        except Outside as exc:
            assert exceptional and str(exc) == 'degree-six dimension'
            diagonal_count += 1
            # Check the actual graph after pulling the second frame to the first.
            pulled = s*kronecker_product(eye(4), data.extension.T)
            assert all(pulled[:, 4*i+j] == -pulled[:, 4*j+i] for i in I for j in I)
            continue
        assert other.graph.col_join(graph).rank() == 8
        assert (other.extension is not None) == exceptional
    assert diagonal_count == int(exceptional)
    print('vertex pairing ranks', dict(sorted(counts.items())), flush=True)


def _basis(matrices):
    return Matrix.hstack(*(a.reshape(16, 1) for a in matrices))


def _change(target, transported):
    y = _basis(target)
    x = _basis(transported)
    p = y.T.rref()[1]
    c = y.extract(p, [0, 1]).inv()*x.extract(p, [0, 1])
    assert c.det() and y*c == x
    a, b, c, d = c
    return Matrix([[a*a, 2*a*b, b*b], [a*c, a*d+b*c, b*d], [c*c, 2*c*d, d*d]])


def frames(rows, data):
    a = Matrix([[1, 4, 3, 5], [5, 3, 2, 0], [2, 3, 1, 0], [2, 1, 7, 1]])
    b = Matrix([[7, 2, 3, 9], [0, 2, 5, 7], [3, 1, 7, 8], [1, 2, 7, 8]])
    left = eye(6)
    left[1, 3], left[2, 4] = 3, -7
    tensor = kronecker_product(a, b)
    assert tensor.det()
    other = recognize(left*rows*tensor.T)
    assert other.graph.col_join(data.graph*tensor.T).rank() == 8
    assert other.four_torsion == data.four_torsion

    def lifts(m):
        return [u.reshape(4, 4) for u in (m[0, :], m[1, :])]

    ca = _change(other.left, [a*q*a.T for q in data.left])
    _change(other.right, [b*q*b.T for q in data.right])
    cb = _change(lifts(other.quotient), lifts(data.quotient*tensor.T))
    equation = ca.T*other.equation*cb
    assert equation/next(u for u in equation if u) == data.equation


def discriminant(data):
    u, v = symbols('u v')
    a, b, c = Matrix([[u*u, u*v, v*v]])*data.equation
    x, y = data.left
    ratio = factor((b*b-4*a*c)/(u*x+v*y).det())
    assert ratio.is_Rational and ratio
    return ratio


def near(r, data):
    # All six still vanish on the same elliptic graph.
    q = r.copy()
    q[0, :] += data.quotient[0, :]
    assert q.rank() == 6 and q.col_join(data.graph).rank() == 8
    try:
        recognize(q)
    except Outside as exc:
        assert str(exc) == 'quartics on vertices'
    else:
        raise AssertionError('A change of the isolated points was missed')


def main():
    assert __debug__
    for name, r, rank, mark in [('ordinary', standard(), 8, False),
                                ('order four shift', standard(1, -1, 2), 6, True),
                                ('rational period two', rational_edge(), 8, True)]:
        data = recognize(r)
        assert data.record()['opposite_rank'] == rank and data.four_torsion == mark
        print(name, 'discriminant ratio', discriminant(data), 'equation', data.equation,
              flush=True)
        frames(r, data)
        if name == 'rational period two':
            assert not any(graph_matrix()*data.graph.T)
            assert data.graph.col_join(rational_edge(neg_point(T))).rank() == 8
            assert data.equation == Matrix([[1, 0, 0], [2, -4, 1], [0, 0, 2]])
        else:
            matches(r, data, rank == 6)
            near(r, data)
    print('Both independent frames, graph, quotient lifts and equation checked')


if __name__ == '__main__':
    main()
