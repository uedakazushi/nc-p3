"""Compare a four-A2 model in E8 with collisions in the degree-three cover.

All root coordinates are multiplied by 3. The glue is the ternary
tetracode. The order-three isometry rotates every triple simultaneously.
No marking of the Picard group of a specific surface is required.
"""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product


def glue():
    return tuple((a, b, (a+b) % 3, (a-b) % 3) for a, b in product(range(3), repeat=2))


@cache
def roots():
    result = set()
    for i in range(4):
        for v in permutations((3, -3, 0)):
            result.add((0,)*(3*i)+v+(0,)*(9-3*i))
    parts = [[(0, 0, 0)], set(permutations((1, 1, -2))), set(permutations((-1, -1, 2)))]
    for word in glue()[1:]:
        assert word.count(0) == 1
        result.update(sum(q, ()) for q in product(*(parts[b] for b in word)))
    return tuple(sorted(result))


def rotate(r):
    return tuple(r[i-i%3+(i+1)%3] for i in range(12))


def dot(r, s):
    n = sum(x*y for x, y in zip(r, s))
    assert n % 9 == 0
    return n//9


@cache
def vector(r):
    return tuple((dot(r, rotate(s))-dot(r, rotate(rotate(s)))) % 3 for s in roots())


def hexagon(r):
    return frozenset(tuple(e*y for y in t) for e in (1, -1)
                     for t in (r, rotate(r), rotate(rotate(r))))


@cache
def incidence():
    reps = sorted({min(hexagon(r)) for r in roots()})
    orthogonal = set()
    for i, j in combinations(range(len(reps)), 2):
        r, s = reps[i], reps[j]
        data = sorted(dot(r, t) for t in (s, rotate(s), rotate(rotate(s))))
        assert data in [[0, 0, 0], [-1, 0, 1]]
        if data[0] == 0:
            orthogonal.add((i, j))
    nbr = tuple(frozenset(j for j in range(len(reps))
                          if (i, j) in orthogonal or (j, i) in orthogonal)
                for i in range(len(reps)))
    lines = set()
    for i, j in orthogonal:
        plane = (nbr[i] & nbr[j]) | {i, j}
        assert len(plane) == 4 and all(plane-{h} <= nbr[h] for h in plane)
        lines.add(tuple(sorted(plane)))
    return nbr, sorted(lines)


def counts(k, plane):
    nbr, _ = incidence()
    removed = plane[:k]
    t = Counter(sum(h not in nbr[i] for h in removed)
                for i in range(40) if i not in removed)
    return tuple(6*t[a]//(3**a) for a in range(k+1))


def table():
    _, lines = incidence()
    rows = []
    for k in range(4):
        choices = {counts(k, flag) for line in lines for flag in permutations(line)}
        row, = choices
        rows.append(row)
    return rows


if __name__ == '__main__':
    nbr, planes = incidence()
    print('Roots, hexagons, orthogonal frames:', len(roots()), len(nbr), len(planes))
    print('Horizontal exceptional curves:', table())
    print('Curves with finite limit:', [sum(3**a*n for a, n in enumerate(row))
                                       for row in table()])
