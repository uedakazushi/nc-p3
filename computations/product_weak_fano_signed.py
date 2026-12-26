"""Integral braid action for all eight characters of the elliptic pencil.

The 40 chords in MINOR are zero-based indices in Chords(8).chords.
The certificate is independent of the search for this set. It uses one
exact integral determinant on the same indices for every character.
"""
from itertools import product
from math import isqrt, prod

import numpy as np
from flint import fmpz_mat

if __package__:
    from .relative_braid import Chords
else:
    from relative_braid import Chords

CASES = tuple(product((1, -1), repeat=3))
MINOR = (1, 2, 7, 12, 13, 15, 17, 18, 19, 21, 22, 24, 26, 27, 29, 31, 32,
         33, 35, 36, 41, 42, 44, 45, 46, 47, 51, 53, 55, 56, 57, 59, 64, 66,
         67, 68, 70, 71, 75, 78)
WORDS = ((0, 1), (2, 3), (0, 28, 8, 6, 4, 2))


class SignedChords:
    def __init__(self, p, q, h):
        assert (p, q, h) in CASES
        self.model = Chords(8)
        self.chords = self.model.chords
        self.signs = [(h if k // 2 == 7 else 1) *
                      ((p, q)[(k // 2) % 2] if k % 2 else 1) for k in range(16)]
        self.weights = np.array([
            [s if len(set(edge).intersection(pair)) == 1 else 1
             for pair in self.model.pairs]
            for s, edge in zip(self.signs, self.model.edges)], dtype=np.int64)

    def act(self, i, v):
        """Signed involution on the last axis (unordered pairs)."""
        return self.weights[i] * v[..., self.model.perms[i]]

    def vectors(self, i, j):
        z = np.zeros(28, dtype=np.int64)
        for k, r in enumerate(self.model.edges[i]):
            for l, t in enumerate(self.model.edges[j]):
                a = self.model.index[tuple(sorted((r, t)))]
                z[a] = (-self.signs[i])**k * (-self.signs[j])**l
        x = np.zeros((16, 28), dtype=np.int64)
        y = np.zeros_like(x)
        x[i] = x[j] = z
        y[j], y[i] = z, -z
        for k in range(i+1, j):
            x[k] = z - self.act(k, z)
        return x, y

    def check_cocycles(self, x, y):
        v = np.zeros_like(x[:, 0])
        for k in reversed(range(16)):
            assert np.array_equal(self.act(k, x[:, k]), -x[:, k])
            v = x[:, k] + self.act(k, v)
        assert not v.any()
        assert not sum(y[:, k] - self.act(k, y[:, k]) for k in range(16)).any()
        if all(s == 1 for s in self.signs):
            for z in x:
                self.model.check_cocycle(z)

    def full_twist(self, i, j, v):
        """Transport a batch of cocycles by the Hurwitz formula."""
        v = v.copy()
        for k in range(j-1, i, -1):
            x, y = v[:, k].copy(), v[:, k+1].copy()
            v[:, k], v[:, k+1] = y, self.act(j, x + self.act(k, y) - y)
        for a, b in ((i, j), (j, i)):
            x, y = v[:, i].copy(), v[:, i+1].copy()
            v[:, i], v[:, i+1] = y, self.act(b, x + self.act(a, y) - y)
        for k in range(i+1, j):
            x, y = v[:, k].copy(), v[:, k+1].copy()
            v[:, k], v[:, k+1] = x - self.act(k, x) + self.act(j, y), x
        return v

    def data(self):
        x, y = map(np.stack, zip(*(self.vectors(*c) for c in self.chords)))
        self.check_cocycles(x, y)
        # At most 448 products of integers bounded by 2.
        g = y.reshape(80, -1) @ x.reshape(80, -1).T
        assert not (g + g.T).any()
        return x, g

    def certificate(self):
        _, g = self.data()
        a = g[np.ix_(MINOR, MINOR)]
        seen = {0}
        for _ in range(len(a)-1):
            seen.update(np.nonzero(a[list(seen)])[1].tolist())
        det = int(fmpz_mat(a.tolist()).det())
        root = isqrt(det) // 2**22
        assert (root * 2**22)**2 == det
        traces = tuple(prod(int(g[w[k-1], w[k]]) for k in range(len(w)))
                       for w in WORDS)
        return root, len(seen), traces


if __name__ == "__main__":
    for case in CASES:
        print(case, SignedChords(*case).certificate())
