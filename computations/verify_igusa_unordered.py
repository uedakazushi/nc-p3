"""Trace carries and unordered marked Igusa categories, using only finite sets."""
from collections import Counter
from functools import reduce
from itertools import permutations, product
from operator import xor


def mul(a, b):
    """Binary coefficients in the basis 1, xi, with xi^2=1+xi."""
    return ((a & 1) * b) ^ ((a >> 1) * ((b << 1) ^ ((b >> 1) * 7)))


def trace(a):
    return a >> 1


def exponent(a, z):
    return ((z & 1) * trace(a) + (z >> 1) * trace(mul(a, 3))
            + 2 * (z == 3) * trace(mul(a, 2))) % 4


def carry(a, b, x):
    c = (exponent(a, x) + exponent(b, x) - exponent(a ^ b, x)) % 4
    assert c % 2 == 0
    return c // 2


def switch(a, b, x):
    return carry(mul(2, a), mul(2, b), x) ^ carry(a, b, mul(2, x))


def shear():
    """Sum the fixed-line and moving-line contributions to the vector quotient."""
    rows = []
    for a in range(4):
        fixed = [y for y in range(1, 4) if trace(mul(a, y))]
        moved = [(x, mul(a ^ b, x)) for b, x in product(range(4), range(1, 4))
                 if switch(a, b, x)]
        rows.append((reduce(xor, (x for x, _ in moved), 0),
                     reduce(xor, (y for _, y in moved), 0),
                     reduce(xor, fixed, 0)))
    return rows


def odd():
    """The negative line of Frobenius is e_xi - e_(xi^2)."""
    negative = (0, 0, 1, -1)
    fixed = []
    for x, y in ((0, 1), (1, 0), (1, 1)):
        image = tuple((-1)**trace(mul(y, z ^ x)) * negative[z ^ x] for z in range(4))
        assert image in (negative, tuple(-v for v in negative))
        fixed.append(int(image == negative))
    nonfixed = sum(trace(mul(x, y)) for x, y in product(range(4), repeat=2)) // 2
    return fixed, (nonfixed + sum(fixed)) % 2, nonfixed % 2


PERMS = tuple(permutations(range(5)))
# Nonzero vectors correspond to pair partitions of the six pentad labels.
MATCH = set()
for p in PERMS:
    MATCH.add(frozenset(frozenset(pair) for pair in ((5, p[0]), p[1:3], p[3:5])))
V = (frozenset(), *MATCH)


def change(p, v):
    q = p + (5,)
    return frozenset(frozenset(q[j] for j in pair) for pair in v)


def parity(p):
    return sum(a > b for j, a in enumerate(p) for b in p[j+1:]) % 2


def orbits():
    vertices = set(product(range(2), V, range(2)))
    result = []
    while vertices:
        bit, v, sign = next(iter(vertices))
        cloud = {(bit, change(p, v), sign ^ parity(p)) for p in PERMS}
        result.append(len(cloud))
        vertices -= cloud
    return sorted(result)


def fixed(p):
    """Return fixed counts for a single parity, before forgetting the ordering."""
    if parity(p):
        return 0, 0
    signs = 0
    # On the pentagon choose r_j a fifth root whose square is the jth root.
    # Each cyclic rotation moves all of these by the same common scalar.
    for r in product((1, -1), repeat=5):
        if r[0] == 1 and all(r[p[j]]*r[j] == r[p[0]] for j in range(5)):
            signs += 1
    return 2*signs, 2*signs*sum(change(p, v) == v for v in MATCH)


def groups():
    for pattern in ("01234", "00123", "00112", "00012", "00011", "00001"):
        yield [p for p in PERMS if all(pattern[i] == pattern[p[i]] for i in range(5))]
    yield [tuple((i+j) % 5 for i in range(5)) for j in range(5)]


def counts():
    result = []
    for group in groups():
        num = list(map(sum, zip(*(fixed(g) for g in group))))
        assert all(v % len(group) == 0 for v in num)
        result.append(tuple(v // len(group) for v in num))
    return result


if __name__ == "__main__":
    print(shear(), odd())
    print(orbits(), Counter(map(fixed, PERMS)))
    print(counts())
