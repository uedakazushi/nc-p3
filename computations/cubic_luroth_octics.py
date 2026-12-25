"""Three octics, ramification divisors, and the four six-dimensional systems."""
from collections import defaultdict
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path
import sys
import sympy as sp
from flint import nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_luroth import pencil
from cubic_polar_net import B

I = (0, 0, 4, -1, 5, 0, -2, 3, -3)
II = (1, -74, 49, -8, -11, 10, 64, -113, 121)
III = (-19, -40, -13, -10, 5, 14, 26, -13, 23)
INTERNAL = (2, 1, 0, 0, 0, 1, -2, 3, -3)


@cache
def identity(n, k):
    unit = tuple(range(n))
    v = {unit: 1}
    for _ in range(k):
        w = defaultdict(int)
        for a, m in v.items():
            for i, j in combinations(range(n), 2):
                b = list(a)
                b[i], b[j] = b[j], b[i]
                w[tuple(b)] += m
        v = w
    return v.get(unit, 0)


@cache
def connected(n, k):
    return identity(n, k)-sum(comb(n-1, i-1)*comb(k, l)*connected(i, l)*identity(n-i, k-l)
                             for i in range(1, n) for l in range(k+1))


def octics(f):
    s, t = B
    x = sp.Symbol('x')
    def form(w):
        return sum(w[i]*s**(5-i)*t**i for i in range(6))
    a, b = map(form, pencil(f))
    z = sum(comb(8, i)*f[i]*s**(8-i)*t**i for i in range(9))
    w = sp.expand(a.diff(s)*b.diff(t)-b.diff(s)*a.diff(t))
    h = sp.discriminant(a.subs({s: x, t: 1})*s+b.subs({s: x, t: 1})*t, x)
    return z, w, h


def degrees(f):
    assert sp.Matrix(5, 5, lambda i, j: f[i+j]).det() != 0
    def count(g):
        h = sp.Poly(g, *B)
        assert h.is_homogeneous and h.total_degree() == 8
        return h.diff(B[0]).gcd(h.diff(B[1])).total_degree()
    return tuple(count(g) for g in octics(f))


def pair_vector(i, j):
    # e_i + e_7 for 0 <= i < 6 are a basis. e_6 + e_7 is their sum.
    return [int(k in (i, j)) ^ int(6 in (i, j)) for k in range(6)]


def difference_rank(n):
    a = list(range(8))
    for i in range(n):
        a[2*i], a[2*i+1] = 2*i+1, 2*i
    return nmod_mat([[x ^ y for x, y in zip(pair_vector(i, 7), pair_vector(a[i], a[7]))]
                     for i in range(6)], 2).rank()


def lie_rank():
    rows = []
    for i, j in combinations(list(range(6))+[7], 2):
        v = pair_vector(i, j)
        rows.append([v[p]*v[q] for p in range(6) for q in range(p, 6)])
    return nmod_mat(rows, 2).rank()


if __name__ == '__main__':
    print('Pluecker degree and transitive tuples:', comb(8, 4)-comb(8, 5), connected(5, 8))
    print('excess:', [degrees(f) for f in (I, II, III, INTERNAL)])
    print('ranks:', [difference_rank(i) for i in range(1, 5)], lie_rank())
