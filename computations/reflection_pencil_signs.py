"""Four Chevalley-Weil multiplicities for an eight-point orbit.

The seven axes are the nonzero vectors of F_2^3 numbered 1 through 7.
The four sets of nontrivial characters of the diagonal sign group consist
of singletons, pairs, lines and noncollinear triples in this plane.
"""

from collections import Counter
from itertools import permutations
from math import lcm

from reflection_pencil_groups import cycle, profiles


def linear_group():
    for a, b, c in permutations(range(1, 8), 3):
        if a ^ b == c:
            continue
        yield bytes(i-1 for i in [a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c])


def kind(mask):
    if mask.bit_count() >= 4:
        mask ^= 127
    total = 0
    for i in range(7):
        if mask & (1 << i):
            total ^= i+1
    return mask.bit_count()+int(mask.bit_count() == 3 and total != 0)


def cycles(g):
    seen = set()
    for i in range(len(g)):
        if i not in seen:
            c = cycle(g, i)
            seen.update(c)
            yield c


def action(g, mask):
    return sum(1 << g[i] for i in range(7) if mask & (1 << i))


def characters(g):
    values = [action(g, m) for m in range(64)]
    return bytes(min(n, n ^ 127) for n in values)


def defects():
    counts = Counter()
    for g in linear_group():
        letters = list(cycles(g))
        orbits = [(kind(c[0]), c) for c in cycles(characters(g))]
        for t in range(128):
            if t.bit_count() % 2:
                continue
            order = lcm(*(len(c)*(2 if sum((t >> i) & 1 for i in c) % 2 else 1)
                          for c in letters))
            if order == 1:
                continue
            dims = [7, 21, 7, 28]
            for k, c in orbits:
                if k and sum((t & m).bit_count() for m in c) % 2 == 0:
                    dims[k-1] -= 1
            counts[(order, *dims)] += 1
    return counts


def answers(rows):
    return [tuple(rows[j] for j in p) for p in profiles(rows, (16, 42, 14, 56))]


if __name__ == '__main__':
    counts = defects()
    rows = sorted(counts)
    for i, row in enumerate(rows, 1):
        print(i, row, counts[row])
    for solution in answers(rows):
        print('Profile:', tuple(rows.index(x)+1 for x in solution), 'orders:',
              tuple(x[0] for x in solution))
