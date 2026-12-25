"""Kummer pair and the 126 roots and 56 weights, in a finite torsion grid."""
from collections import Counter
from itertools import combinations, combinations_with_replacement

from reflection_pair_period import octad_roots, period


def coefficient_table():
    def row(u, v, t, l):
        assert (u+v) % 2 == 0
        return (u+v)//2, (u-v)//2, t % 2, l % 2

    roots = Counter(row(*period(v, b)) for _, v, b in octad_roots())
    weights = Counter()
    for i, j in combinations(range(8), 2):
        v = [int(k in (i, j)) for k in range(8)]
        x, y, t, _ = period(v, 0)
        for sign in (1, -1):
            weights[row(sign*x, sign*y, t, int(sign == -1))] += 1
    return roots, weights


class Pair:
    def __init__(self, n, t, l):
        if n % 2 or not (t or l):
            raise ValueError("even grid size and a nontrivial subgroup required")
        self.n = n
        self.size = n*n
        self.two = [0, n//2, n*n//2, n*(n+1)//2]
        self.h = {0, self.two[t], self.two[l], self.two[t ^ l]}
        self.quotient = [min(self.add(i, a) for a in self.h)
                         for i in range(n*n)]
        self.a = max(self.quotient[i] for i in self.two)
        self.tables = []
        for table in coefficient_table():
            self.tables.append([(u, v, self.two[i*t ^ j*l], mult)
                                for (u, v, i, j), mult in table.items()])

    def add(self, i, j):
        n = self.n
        return ((i//n+j//n) % n)*n+(i+j) % n

    def times(self, u, i):
        return (u*(i//self.n) % self.n)*self.n+(u*i) % self.n

    def signed(self, i):
        return min(self.quotient[i], self.quotient[self.times(-1, i)])

    def plane(self, z, w):
        z, w = self.signed(z), self.signed(w)
        if self.a == z:
            z, w = w, z
        if self.a == w:
            z = min(z, self.signed(self.add(z, self.a)))
        return tuple(sorted((z, w)))

    def distributions(self, z, w):
        roots, weights = [], []
        for out, rows in zip((roots, weights), self.tables):
            for i, j, k, m in rows:
                b = self.add(self.add(self.times(i, z), self.times(j, w)), k)
                out.extend([b]*m)
        key = min(tuple(sorted(self.quotient[self.add(x, h)] for x in weights))
                  for h in (0, self.a))
        return tuple(sorted(roots)), key

    def verify(self):
        plane, joint, roots = {}, {}, set()
        for z, w in combinations_with_replacement(range(self.size), 2):
            p = self.plane(z, w)
            d = self.distributions(z, w)
            assert plane.setdefault(p, d) == d
            assert joint.setdefault(d, p) == p
            roots.add(d[0])
        return len(roots), len(plane)


if __name__ == "__main__":
    for t, l in ((0, 1), (1, 0), (1, 1), (1, 2)):
        print(t, l, Pair(8, t, l).verify())
