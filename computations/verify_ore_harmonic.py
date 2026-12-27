"""Harmonic cone: an independent rank bound and the six-line projections."""
from collections import Counter
from fractions import Fraction
from itertools import combinations

import sympy as sp


def character_counts(modulus):
    """Use polynomial basis digits over F_13, coefficient of 1 first."""
    p = 13
    n = len(modulus)
    values = range(p**n)
    digits = [tuple((x // p**i) % p for i in range(n)) for x in values]

    def encode(a):
        return sum((value % p) * p**i for i, value in enumerate(a))

    def multiply(x, y):
        c = [0] * (2*n - 1)
        for i, a in enumerate(digits[x]):
            for j, b in enumerate(digits[y]):
                c[i+j] += a*b
        for i in range(2*n-2, n-1, -1):
            for j, a in enumerate(modulus):
                c[i-n+j] -= c[i]*a
        return encode(c[:n])

    def plus_scalar(x, a):
        return x - x % p + (x + a) % p

    # For degrees at most three it suffices to exclude a root.
    if n > 1:
        assert all((x**n + sum(c * x**i for i, c in enumerate(modulus))) % p
                   for x in range(p))
    squares = [multiply(t, t) for t in values]
    assert len(set(squares)) * 2 == len(values) + 1
    chi = [-1] * len(values)
    for x in squares:
        chi[x] = 1
    chi[0] = 0

    def translate_character(shift):
        arr = chi
        for i, a in enumerate(digits[shift]):
            if not a:
                continue
            size = p**(i+1)
            start = a * p**i
            arr = [entry for j in range(0, len(values), size)
                   for entry in (arr[j+start:j+size] + arr[j:j+start])]
        return arr

    counts = Counter()
    for t, t2 in enumerate(squares):
        f = translate_character(multiply(t, plus_scalar(t2, 1)))
        g = translate_character(multiply(t, multiply(12, plus_scalar(t2, 4))))
        counts.update(a*b*c for a, b, c in zip(chi, f, g))
    return counts[-1], counts[0], counts[1]


def frobenius():
    data = [character_counts(m) for m in ((0,), (1, 3), (1, 0, 4))]
    a, b, c = [p - n for n, _, p in data]
    assert (a, b, c) == (2, -490, -3502)
    e2, r2 = divmod(a*a - b, 2)
    e3, r3 = divmod(a**3 - 3*a*b + 2*c, 6)
    assert r2 == r3 == 0 and e3 and a % 13
    coeffs = [1, -a, e2, -e3, 13**2 * e2, -13**4 * a, 13**6]
    z = sp.Symbol('z')
    poly = sp.Poly.from_list(coeffs, z, modulus=3)
    for n in (1, 2, 3):
        assert sp.gcd(poly, sp.Poly(z**(3**n)-z, z, modulus=3)).degree() == 0
    assert {i for i in range(13) if ((i*i+1)*(i*i+4)*(2*i*i+5)) % 13 == 0} == {
        2, 3, 5, 8, 10, 11
    }
    return data, coeffs


def projections():
    pts = [(1, 0, 0), (0, 1, 0), (0, 0, 1),
           (5, -5, -1), (4, -8, -1), (3, -9, -1)]

    def det(i, j, k):
        x, y, z = pts[i]
        a, b, c = pts[j]
        r, s, t = pts[k]
        return x*(b*t-c*s) - y*(a*t-c*r) + z*(a*s-b*r)

    triples = {}
    for i, j in combinations(range(6), 2):
        rest = [t for t in range(6) if t not in (i, j)]
        rays = [Fraction(det(i, a, b), det(j, a, b))
                for a, b in combinations(rest, 2)]
        assert len(set(rays)) == 6 and all(rays)
        ratios = [rays[h] / rays[5-h] for h in range(3)]
        triple = tuple(sorted(x + 2 + 1/x for x in ratios))
        assert len(set(triple)) == (1 if j == 1 else 2 if i >= 2 else 3)
        if i >= 2:
            assert all(triple)
        triples[i, j] = triple
    assert triples[0, 1] == (0, 0, 0)
    assert len(set(triples.values())) == 11
    return triples


if __name__ == "__main__":
    print(frobenius())
    for key, values in projections().items():
        print(key, *values)
