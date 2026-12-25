"""Quadratic refinements, exceptional curves and seven-sets on the other plane."""

from collections import Counter
from functools import cache
from itertools import combinations

K = (3, -1, -1, -1, -1, -1, -1, -1)
H = (1, 0, 0, 0, 0, 0, 0, 0)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def inner(a, b):
    return 2*a[0]*b[0] - sum(x*y for x, y in zip(a, b))


def exceptional():
    basis = [tuple(int(i == j) for j in range(8)) for i in range(1, 8)]
    first = basis + [sub(sub(H, a), b) for a, b in combinations(basis, 2)]
    return first + [sub(K, a) for a in first]


def residue(a):
    return sum((n % 2) << i for i, n in enumerate(a))


def square(z):
    return 2*(z & 1) - z.bit_count()


def space():
    # Even subsets of eight modulo complementation.
    return [z for z in range(128) if z.bit_count() % 2 == 0]


def form(e, z):
    return (square(z)//2 + (z & e).bit_count()) % 2


def bitangent(e):
    return min(e, e ^ 255)


@cache
def sets_of_seven():
    curves = exceptional()
    disjoint = {i: {j for j in range(i+1, len(curves)) if not inner(a, curves[j])}
                for i, a in enumerate(curves)}
    chosen = []

    def search(block, candidates):
        if len(block) == 7:
            chosen.append(tuple(sorted(residue(curves[i]) for i in block)))
            return
        if len(block)+len(candidates) < 7:
            return
        for i in candidates:
            search(block+[i], candidates & disjoint[i])

    search([], set(range(len(curves))))
    return chosen


def incidences():
    rows = [tuple(sorted(bitangent(e) for e in block)) for block in sets_of_seven()]
    return Counter(rows), Counter(e for row in set(rows) for e in row)


if __name__ == "__main__":
    rows, degrees = incidences()
    print("curves and bitangents:", len(exceptional()), len(degrees))
    print("sevens:", len(sets_of_seven()), len(rows))
    print("degrees:", sorted(set(degrees.values())))
