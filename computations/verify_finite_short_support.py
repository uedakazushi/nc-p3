"""Test the two edge conormals on all subsets of size <=6 at the split Walsh point."""
from collections import Counter
from itertools import combinations, product

from flint import nmod_mat

from verify_three_exterior_spaces import K, P, S, T, X, coordinates, edge, horizontal, matrices, one


def normal(outer, central):
    q, e = edge(outer, central)
    h = nmod_mat([[(int(i == k) * central[p][j] - int(j == k) * central[p][i]) * q[p, a]
                   for a, (i, j) in product(range(10), T)] for p, k in product(X, K)], P)
    m = h * e
    assert m.rank() == 15
    return m


def main():
    assert P == 53 and __debug__
    u, v, w = coordinates()
    _, second = matrices()
    z = [one(nmod_mat([[sum(a[i] * second[j, 4*i+l] for i in K)
                       for l in K] for j in range(16)], P)) for a in u]
    letters = [u, v, w, z]
    for i, central in enumerate(letters):
        neighbors = letters[i-1], letters[(i+1) % 4]
        pair = horizontal(*(normal(l, central) for l in neighbors))
        assert pair.rank() == 30
        rows = pair.tolist()
        profile = Counter()
        for c in combinations(X, 6):
            h = nmod_mat([rows[p*4+r] for p in c for r in K], P).rank()
            profile[h] += 1
            if h != 18:
                for l in neighbors:
                    assert nmod_mat([l[p] for p in c], P).rank() == 3
                    assert nmod_mat([[l[p][a]*l[p][b] for a, b in S] for p in c], P).rank() == 5
                # Every five-set having a full-rank six-set extension already passes.
                for d in combinations(c, 5):
                    assert nmod_mat([rows[p*4+r] for p in d for r in K], P).rank() == 15
        assert profile == {18: 38744, 17: 16}
        print("PASS F_53, center", i, "all <=5 surjective, six-set ranks", dict(profile))


if __name__ == "__main__":
    main()
