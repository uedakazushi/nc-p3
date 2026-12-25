"""Invariant marks and translation torsors for the Prym of an etale double cover."""
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_symplectic import pairing

V = range(64)


def transvection(w, x):
    return (x ^ w) if pairing(w, x) else x


def coset(s, x):
    return min(x, x ^ s)


def fixed(u, v):
    assert pairing(u, v)
    s = u ^ v
    stabilizers = [w for w in V if w and not (pairing(w, u) or pairing(w, v))]+[s]
    fixed_vectors = [x for x in V if x and
                     all(transvection(w, x) == x for w in stabilizers)]
    fixed_marks = [x for x in V if x and x == coset(s, x) and
                   all(coset(s, transvection(w, x)) == x for w in stabilizers)]
    return fixed_vectors, fixed_marks


def torsor(s):
    assert s
    differences = {coset(s, v) for v in V if not pairing(s, v)}
    marks = {coset(s, v) for v in V if pairing(s, v)}
    return differences, marks


def check():
    return sum(fixed(u, v) == ([u ^ v], [u]) for u, v in combinations(V, 2) if pairing(u, v))


if __name__ == '__main__':
    print('pairs with uniquely fixed sum and nonzero residue:', check())
    print('translation group and marks for s=9:', torsor(9))
