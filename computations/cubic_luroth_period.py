"""Polar K3 surfaces: spanning by periods and their derivatives at a smooth member."""
from itertools import combinations_with_replacement
from math import comb
from flint import nmod_mat

F = (2, 1, 4, -1, 5, 0, -2, 3, -3)


def basis(k):
    return [(2*k-i, i, 3*k-j-l, j, l) for i in range(2*k+1)
            for j in range(3*k+1) for l in range(3*k+1-j)]


def coefficient(m):
    return comb(m[0]+m[1], m[1])*comb(sum(m[2:]), m[3])*comb(m[2]+m[4], m[2])


def index(m):
    return m[1]+m[3]+2*m[4]


def product(a, b):
    c = {}
    for n, x in a.items():
        for m, y in b.items():
            t = tuple(i+j for i, j in zip(m, n))
            c[t] = c.get(t, 0)+x*y
    return c


def act(f, i, j):
    g = {}
    for n, x in f.items():
        if n[j]:
            m = list(n)
            m[i] += 1
            m[j] -= 1
            g[tuple(m)] = x*n[j]
    return g


def rows(f=F, k=2):
    poly = {m: f[index(m)]*coefficient(m) for m in basis(1)}
    var = [{m: coefficient(m) for m in basis(1) if index(m) == i} for i in range(9)]
    mon = basis(k)
    def row(g):
        return [g.get(m, 0) for m in mon]
    rel = []
    # Lie derivatives of P Omega / poly^k under z_i d/dz_j, allowing trace.
    for i in range(5):
        for j in range(5):
            if (i < 2) != (j < 2):
                continue
            h = act(poly, i, j)
            for n in basis(k-1):
                b = {n: 1}
                left = act(b, i, j)
                if i == j:
                    left[n] = left.get(n, 0)+1
                rel.append([v-k*u for u, v in zip(row(product(h, b)), row(product(poly, left)))])
    extra = []
    for ids in combinations_with_replacement(range(9), k):
        v = {(0,)*5: 1}
        for i in ids:
            v = product(v, var[i])
        extra.append(row(v))
    return rel, extra


def ranks(f=F, k=2, p=101):
    r, b = rows(f, k)
    return len(basis(k)), nmod_mat(r, p).rank(), nmod_mat(r+b, p).rank()


if __name__ == '__main__':
    for k in (1, 2, 3):
        print(k, ranks(k=k), flush=True)
