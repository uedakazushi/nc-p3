"""Spectra only. No coefficient data or regularity tests enter these counts."""
from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement
from math import gcd

# Normalized (order, sorted exponents, operation) projection of the fixed
# CLASSIFICATION_ATLAS.csv, no header and one Unix newline per record.
INDEX_HASH = "a4ad19d0ae51a0468615abe63e43a5c42e9f8080ee8b4dc7f1fec708bd45c1ef"


def ordered(values):
    return tuple(sorted(v % 16 for v in values))


def power(row, k):
    return ordered(k*v for v in row)


def reference():
    L, M, N = {0, 4, 8, 12}, {2, 6}, {1, 3}
    rows = [(shift, pattern) for pattern, shifts in [
        ((0, 0, 0, 0), L), ((0, 0, 0, 8), L | M),
        ((0, 0, 8, 8), {0, 4} | M), ((0, 0, 4, 8), L | {2, 14} | N),
        ((0, 0, 8, 12), L | M | N), ((0, 0, 4, 12), M | N),
        ((0, 4, 8, 12), {0, 2} | N)] for shift in shifts]
    ref = {ordered(v+s for v in pattern) for s, pattern in rows}
    assert len(rows) == len(ref) == 38
    return ref


def order(row):
    return 16 // gcd(16, *row)


def verify():
    ref = reference()
    data = []
    for row in sorted(ref, key=lambda v: (order(v), v)):
        n = order(row)
        entries = ' '.join(str(v*n//16) for v in row)
        op = 'opposite' if row in {(4, 12, 12, 12), (12,)*4} else 'direct'
        data.append(f"{n},{entries},{op}\n")
    assert sha256(''.join(data).encode()).hexdigest() == INDEX_HASH
    assert Counter(map(order, ref)) == {1: 1, 2: 4, 4: 14, 8: 11, 16: 8}
    powers = {row: {power(row, k) for k in (1, 5, 9, 13)} for row in ref}
    union = set.union(*powers.values())
    assert len(union) == sum(map(len, powers.values())) == 64
    assert Counter(map(len, powers.values())) == {1: 24, 2: 8, 4: 6}
    assert {power(row, -1) for row in union} == union
    inverse = {row: next(key for key, orb in powers.items() if power(row, -1) in orb)
               for row in ref}
    assert all(inverse[inverse[k]] == k for k in ref)
    assert sum(k == v for k, v in inverse.items()) == 8
    assert len({min(k, v) for k, v in inverse.items()}) == 23
    low = {v for v in ref if order(v) <= 4}
    adjacent = {ordered([a]*i+[a+4]*(4-i)) for a in range(0, 16, 4) for i in range(1, 4)}
    torus = {ordered([a, a, a+4, a-4]) for a in range(0, 16, 4)}
    assert (len(low), len(adjacent), len(torus)) == (19, 12, 4)
    assert low | adjacent | torus == set(combinations_with_replacement(range(0, 16, 4), 4))
    chosen = low | {(2, 2, 10, 10), (2, 6, 10, 14)}
    assert len(chosen) == 21 and chosen <= ref
    print("PASS: 38 reference spectra, 64 under powers, 23 with opposites")
    print("PASS: 35 fourth-root multisets = 19 + 12 + 4, 21 selected spectra")


if __name__ == "__main__":
    verify()
