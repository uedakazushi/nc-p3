"""Extremal odd degrees, exceptional norms and the eight plane models."""

from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walsh_plane_bitangents import K, bitangent, exceptional, inner, residue, sub


@cache
def plane_groups():
    result = defaultdict(list)
    for a in range(1, 9):
        for row in combinations_with_replacement(range(a), 7):
            if sum(row) != 3*a-3 or sum(v*v for v in row) != a*a-1:
                continue
            for b in sorted(set(permutations(row))):
                d = sub((a,)+tuple(-x for x in b), K)
                result[residue(d)].append(d)
    return dict(result)


def edges(group):
    return {(i, j): tuple((x+y)//2 for x, y in zip(group[i], group[j]))
            for i, j in combinations(range(len(group)), 2)}


def extremal(t):
    if t < 1:
        raise ValueError(t)
    degree = isqrt(8*t-8)+1
    if degree % 2 == 0:
        degree += 1
    return degree, (degree**2+7)//8 - t


def gram(t, group):
    """Four times the Gram entries of all sixteen classes."""
    degree, _ = extremal(t)
    eps = 1 if degree % 4 == 1 else -1
    n = (degree-eps)//4
    f = [tuple(2*n*x+eps*y for x, y in zip(K, d)) for d in group]
    vv = -2*(4*t-3)
    return [[2*inner(f[i % 8], f[j % 8])+(-1)**(i//8+j//8)*vv
             for j in range(16)] for i in range(16)]


if __name__ == '__main__':
    groups = plane_groups()
    print('plane classes, residues:', sum(map(len, groups.values())), len(groups))
    print('degree and genus:', [extremal(t) for t in range(1, 8)])
    sets = {frozenset(bitangent(residue(e)) for e in edges(g).values())
            for g in groups.values()}
    print('distinct edge sets:', len(sets), 'cardinality:', len(sets.pop()))
