"""Four square-image conormals on the split Walsh sample over F_53."""
from itertools import combinations, product
from flint import nmod_mat
from verify_three_exterior_spaces import (K, S, X, P, coordinates, edge, horizontal,
                                          kernel, matrices, one)


def normal(l, square, other, odd):
    """Move each conormal to Q tensor Q-perp in D tensor D."""
    pairs = list(product(range(10), repeat=2))
    m = nmod_mat([[((i == k)*l[p][j]+(j == k)*l[p][i])*other[p, b]
                   for (i, j), b in product(S, range(10))]
                  for p, k in product(X, K)], P)
    assert m.rank() == 64
    lift = nmod_mat([[square[p, a]*other[r, b] for a, b in pairs]
                     for x, y in product(X, repeat=2)
                     for p, r in [(y, x) if odd else (x, y)]], P)
    return lift * kernel(m)


def main():
    u, v, w = coordinates()
    _, second = matrices()
    z = [one(nmod_mat([[sum(a[i]*second[j, 4*i+l] for i in K)
                       for l in K] for j in range(16)], P)) for a in u]
    letters = [u, v, w, z]
    for l, r in [(u, w), (v, z)]:
        assert nmod_mat([[a[i]*b[j] for i, j in product(K, repeat=2)]
                         for a, b in zip(l, r)], P).rank() == 16
    squares = [edge(u, v)[0], nmod_mat([[a[i]*a[j] for i, j in S] for a in v], P),
               edge(w, v)[0], edge(z, u)[0]]
    # edge(z,u) gives the complement of the unweighted U square.
    # Change its trace to the complement of the normalized U square.
    for p in X:
        idx = next(i for i in K if u[p][i])
        scale = squares[0][p, S.index((idx, idx))] / (u[p][idx]**2)
        for j in range(10):
            squares[3][p, j] /= scale
    for i in range(4):
        assert squares[i].rank() == horizontal(squares[i], squares[i-2]).rank() == 10
        assert (squares[i].transpose()*squares[i-1]).rank() == 0
    ns = [normal(l, squares[i], squares[1-i % 2], i % 2)
          for i, l in enumerate(letters)]
    for n in range(1, 5):
        for indices in combinations(K, n):
            adjacent = n == 2 and (indices[1] - indices[0]) % 2
            expected = 36 if n == 1 else 51 if adjacent else 66
            assert horizontal(*(ns[i] for i in indices)).rank() == expected
    print("PASS F_53: four normals 36, adjacent 51, opposite 66, triples and total 66")


if __name__ == "__main__":
    main()
