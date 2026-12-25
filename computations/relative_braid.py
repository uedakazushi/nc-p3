"""Braid monodromy on two-element subsets of a simply branched elliptic pencil.

All actions on cochains are integral. A rank modulo 1009 gives a lower
bound in characteristic zero. The proof of the general statement in the
text uses the path remaining after deleting the two ends of one edge.
"""
from itertools import combinations

import numpy as np
from flint import nmod_mat


class Chords:
    def __init__(self, n):
        self.n = n
        self.pairs = list(combinations(range(n), 2))
        self.index = {p: i for i, p in enumerate(self.pairs)}
        self.edges = [(i, (i + 1) % n) for i in range(n) for _ in range(2)]
        self.perms = [self.perm(a) for a in self.edges]
        self.chords = [(i, j) for i, j in combinations(range(2*n), 2)
                       if set(self.edges[i]).isdisjoint(self.edges[j])]

    def perm(self, a):
        r, s = a
        h = list(range(self.n))
        h[r], h[s] = s, r
        return [self.index[tuple(sorted((h[i], h[j])))] for i, j in self.pairs]

    def vectors(self, i, j):
        z = np.zeros(len(self.pairs), dtype=np.int64)
        for k, x in enumerate(self.edges[i]):
            for l, y in enumerate(self.edges[j]):
                z[self.index[tuple(sorted((x, y)))]] = (-1)**(k+l)
        x = np.zeros((2*self.n, len(z)), dtype=np.int64)
        y = np.zeros_like(x)
        x[i] = x[j] = z
        y[j], y[i] = z, -z
        for k in range(i+1, j):
            x[k] = z - z[self.perms[k]]
        return x, y

    def check_cocycle(self, x):
        for p, v in zip(self.perms, x):
            assert np.array_equal(v[p], -v)
        assert not np.any(x[::2].sum(axis=0) - x[1::2].sum(axis=0))
        for i in range(self.n):
            assert not np.any(x[:, [i in a for a in self.pairs]].sum(axis=1))

    def full_twist(self, i, j, v):
        """Move j next to i, twist twice, then undo the moves."""
        v = v.copy()
        a, b = self.perms[i], self.perms[j]
        for k in range(j-1, i, -1):
            v[k], v[k+1] = v[k+1].copy(), (v[k]+v[k+1][self.perms[k]]-v[k+1])[b]
        for p, q in ((a, b), (b, a)):
            v[i], v[i+1] = v[i+1].copy(), (v[i]+v[i+1][p]-v[i+1])[q]
        for k in range(i+1, j):
            v[k], v[k+1] = v[k]-v[k][self.perms[k]]+v[k+1][b], v[k].copy()
        return v

    def certificate(self):
        x, y = zip(*(self.vectors(i, j) for i, j in self.chords))
        for v in x:
            self.check_cocycle(v)
        a = np.array(x).reshape(len(x), -1) @ np.array(y).reshape(len(y), -1).T
        assert not np.any(a+a.T)
        seen = {0}
        while True:
            before = len(seen)
            seen.update(np.flatnonzero(np.any(a[list(seen)] != 0, axis=0)))
            if before == len(seen):
                break
        return len(x), len(seen), nmod_mat(a.tolist(), 1009).rank()


if __name__ == "__main__":
    for size in range(5, 10):
        print(size, Chords(size).certificate())
