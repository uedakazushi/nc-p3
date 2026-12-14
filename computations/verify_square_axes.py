"""Opposite exchange on the whole six-dimensional cyclic pure-square space.

Use cyclic letter order 0,1,3,2. Exact coefficients in Q(i).
"""
from itertools import product

import sympy as sp


def main():
    h, d, e, r, p, q = basis = sp.symbols("h d e r p q")
    weights = {}
    for word, value in zip(("0003", "0011", "0101", "0123", "0132", "0231"), basis):
        letters = [(0, 1, 3, 2)[int(j)] for j in word]
        for shift, rot in product(range(4), repeat=2):
            key = tuple((letters[(j + rot) % 4] + shift) % 4 for j in range(4))
            assert weights.setdefault(key, value) == value
    assert len(weights) == 64
    for u, b in product(range(4), repeat=2):
        constraints = []
        for a, x, c, y in product(range(4), repeat=4):
            before = weights.get((a, x, c, y), 0)
            after = weights.get(((c + u) % 4, x, (a - u) % 4, y), 0)
            constraints.append(after - sp.I ** ((b * (c - a + u)) % 4) * before)
        solution, = sp.linsolve(constraints, basis)
        subst = dict(zip(basis, solution))
        if u % 2 or (u == 0 and b == 0):
            relation = p - q
        elif u == 2 and b % 2 == 0:
            relation = d - (-1) ** (b // 2) * r
        else:
            relation = r
        assert sp.expand(relation.xreplace(subst)) == 0
    print("16 opposite exchanges, 256 words each: PASS")


if __name__ == "__main__":
    main()
