"""The 28 classes in the dual polarization and the 112 nodes.

Elliptic group examples use the subgroup Z^2 plus a cyclic group of order
four. Its free generators stand for two independent points, and the nonzero
point of order two is used to pair the eight branch points.
"""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod

full = (1 << 8)-1


def normalize(bits):
    """Even subsets of the octad modulo complementation."""
    if bits < 0 or bits > full or bits.bit_count() % 2:
        raise ValueError("Expected an even subset of eight letters")
    return min(bits, bits ^ full)


def mask(i, j):
    return normalize((1 << i) ^ (1 << j))


def pairing(a, b):
    return (a & b).bit_count() % 2


def span(vectors):
    space = {0}
    for a in vectors:
        space |= {normalize(a ^ b) for b in space}
    return space


def pair_space():
    pairs = {mask(i, j) for i, j in combinations(range(8), 2)}
    whole = span(pairs)
    assert all(a == 0 or any(pairing(a, b) for b in pairs) for a in whole)
    assert all(not pairing(a, a) for a in whole)
    gram = [[pairing(mask(0, j), mask(0, k)) for k in range(1, 7)] for j in range(1, 7)]
    image = {0}
    for row in gram:
        bits = sum(v << j for j, v in enumerate(row))
        image |= {bits ^ a for a in image}
    assert len(image) == 64
    return len(pairs), len(whole), len(whole-pairs-{0})


def matchings(letters, k):
    if not k:
        yield ()
        return
    for a, b in combinations(letters, 2):
        for rem in matchings([x for x in letters if x > a and x != b], k-1):
            yield ((a, b),) + rem


def kernels():
    for k in range(5):
        subgroups = Counter()
        for m in matchings(range(8), k):
            group = frozenset(span(mask(i, j) for i, j in m))
            assert len(group) == 2**min(3, k)
            assert all(not pairing(a, b) for a, b in product(group, repeat=2))
            subgroups[group] += 1
        assert len(set(subgroups.values())) == 1
        yield k, sum(subgroups.values()), len(subgroups), len(next(iter(subgroups)))


def add(a, b):
    return a[0]+b[0], a[1]+b[1], (a[2]+b[2]) % 4


def total(points):
    out = (0, 0, 0)
    for p in points:
        out = add(out, p)
    return out


def examples():
    # L=O(4 origin); reflection p -> n-p, T=(0,0,2)
    for n in (0, 1):
        points = [(x*sign, y*sign, (shift+(n if sign < 0 else 0)) % 4)
                  for (x, y), sign, shift in product([(1, 0), (0, 1)], (1, -1), (0, 2))]
        assert len(set(points)) == 8 and total(points) == (0, 0, 0)
        assert total(points[::2]) in [(0, 0, 0), (0, 0, 2)]
        sums = defaultdict(list)
        for i, j in combinations(range(8), 2):
            sums[add(points[i], points[j])].append((i, j))
        counts = Counter(map(len, sums.values()))
        assert sum(4*k*c for k, c in counts.items()) == 112
        splits = []
        for p, m in sums.items():
            if len(m) == 4:
                splits.append((1, 3) if add(p, p) == (0, 0, 0) else (2, 2))
        yield n, dict(counts), splits


def types(k):
    r = min(k, 3)
    return (1,)*(1+r)+(2,)*(3-r)


if __name__ == '__main__':
    print("Pairs, total, other nonzero", pair_space())
    for k, count, groups, degree in kernels():
        assert prod(types(k))*degree == 8
        print("Nodes, matchings, groups, degree, type", k, count, groups, degree, types(k))
    for n, counts, splits in examples():
        print("Translation coordinate, sum multiplicities, genera", n, counts, splits)
