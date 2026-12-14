"""Over Q, recover all crossed trisecants of the five-square symmetric window."""

from collections import Counter, defaultdict
from itertools import combinations

from sympy import Matrix, eye, kronecker_product

from verify_finite_square_chart import frame, products


def triples(points):
    result = {}
    for triple in combinations(range(20), 3):
        if points[list(triple), :].rank() == 2:
            for i in triple:
                pair = tuple(j for j in triple if j != i)
                assert pair not in result
                result[pair] = i
    assert len(result) == 120
    return result


def verify():
    X, Y = frame()
    rows = range(20)
    forms = Matrix.hstack(*products(X, Y).nullspace()).T
    assert forms.rows == 6

    def edge(x, y):
        return forms * kronecker_product(x, y)

    left = [edge(X[i, :].T, eye(4)) for i in rows]
    right = [edge(eye(4), Y[i, :].T) for i in rows]
    values = [matrix * Y.T for matrix in left]
    assert all(values[i][:, i].is_zero_matrix for i in rows)
    assert all(matrix.rank() == 3 for matrix in left + right)
    ext = {(i, j): 5-left[i].row_join(right[j]).rank() for i in rows for j in rows}
    assert Counter(ext.values()) == {-1: 20, 2: 20, 0: 360}  # -1 denotes a transverse diagonal
    mate = {i: j for (i, j), d in ext.items() if d == 2}
    assert len(mate) == 20 and all(mate[mate[i]] == i for i in rows)
    assert all(X[i, :] == Y[mate[i], :] for i in rows)
    assert all(forms[:, 4*i+j] == forms[:, 4*j+i] for i, j in combinations(range(4), 2))
    first, second = triples(X), triples(Y)
    assert first.keys() == second.keys()
    pairs = defaultdict(set)
    for pair, r in first.items():
        s = second[pair]
        assert mate[r] == s
        pairs[r, s].add(pair)
    assert len(pairs) == 20
    for (r, s), expected in pairs.items():
        # Use a coordinate projection giving a volume form on I_r = J_s.
        indices = list(left[r].T.rref()[1])
        c = values[r][indices, s]
        recovered, support = set(), []
        for p in set(rows) - {r, s}:
            a, b = values[r][indices, p], values[p][indices, s]
            columns = a.row_join(b)
            assert columns.rank() == 2
            if columns.row_join(c).det():
                support.append(p)
                continue
            alpha, beta = columns.gauss_jordan_solve(c)[0]
            assert alpha and beta
            x, y = X[p, :]-X[r, :]/beta, Y[p, :]-Y[s, :]/alpha
            assert edge(x.T, y.T).is_zero_matrix
            q, = [j for j in rows if X[j, :].col_join(x).rank() == 1]
            assert Y[q, :].col_join(y).rank() == 1
            recovered.add(tuple(sorted((p, q))))
        assert len(support) == len(recovered) == 6 and expected == recovered
        assert X[support, :].rank() == Y[support, :].rank() == 3
    print("PASS: ten double Ext pairs, forty lines on each side and all 20 x 6 inverse pairs")


if __name__ == "__main__":
    verify()
