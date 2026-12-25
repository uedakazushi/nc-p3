"""Cubic resolvents of elliptic octad pencils. All products act on the left."""

from collections import Counter
from functools import cache, reduce
from itertools import permutations, product

from reflection_pencil_groups import conjugate, cycle_type, inverse, multiply
from reflection_spin import EVEN, restrict
from reflection_triality import FLIPS, IDENTITY, TRIALITY, line_action, triple


@cache
def symmetric(n):
    return tuple(map(bytes, permutations(range(n))))


def transitive(gs):
    orbit = {0}
    while True:
        more = orbit | {g[i] for i in orbit for g in gs}
        if more == orbit:
            return len(orbit) == len(gs[0])
        orbit = more


@cache
def canonical(gs):
    return min(tuple(conjugate(g, p) for p in gs)
               for g in symmetric(len(gs[0])))


@cache
def branch_orbits(n, k):
    simple, cubic = [tuple(p for p in symmetric(n)
                           if cycle_type(p) == (1,)*(n-m)+(m,))
                     for m in (2, 3)]
    choices = [simple]*(6-2*k)+[cubic]*k
    result = []
    for seq in product(*choices[:-1]):
        last = inverse(reduce(multiply, seq))
        if last not in choices[-1]:
            continue
        gs = seq+(last,)
        if transitive(gs) and gs == canonical(gs):
            result.append(gs)
    return tuple(result)


def resolvent(gs):
    return canonical(tuple(triple(p) for p in gs))


def counts(k):
    threes, fours = branch_orbits(3, k), branch_orbits(4, k)
    blocks = Counter(map(resolvent, fours))
    assert set(blocks) == set(threes)
    return len(threes), len(fours), sorted(set(blocks.values()))


def pair_characters():
    """Compare the three signs measuring exchange of the two parts."""
    tested = 0
    for g in EVEN:
        maps = tuple(restrict(line_action(conjugate(w, g)), 0)
                     for w in (IDENTITY, TRIALITY, multiply(TRIALITY, FLIPS[0])))
        assert len({triple(x) for x in maps}) == 1
        for i in range(1, 4):
            if triple(maps[0])[i-1] == i-1:
                tested += 1
                assert sum(p[0] not in (0, i) for p in maps) % 2 == 0
    return tested


if __name__ == '__main__':
    print('Partition stabilizers:', pair_characters())
    for k in range(4):
        print(k, *counts(k))
