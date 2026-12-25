"""Bitangent patterns for two exchanged plane quartics and their Brauer groups."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walsh_plane_bitangents import bitangent, exceptional, residue


def bases(n, k):
    """All k-subspaces in reduced row echelon form over F2."""
    for pivots in combinations(range(n), k):
        slots = [(i, j) for i, p in enumerate(pivots)
                 for j in range(p+1, n) if j not in pivots]
        for values in product((0, 1), repeat=len(slots)):
            rows = [1 << p for p in pivots]
            for value, (i, j) in zip(values, slots):
                rows[i] |= value << j
            yield tuple(rows)


def span(rows):
    values = [0]
    for r in rows:
        values += [r ^ x for x in values]
    return frozenset(values)


E = frozenset(bitangent(residue(c)) for c in exceptional())


@cache
def counts():
    return [Counter(len(E & span(b)) for b in bases(7, k)) for k in range(8)]


def model(i, j):
    """Smith bases for M, M', with Phi and Psi multiplying to two."""
    if len(i) + len(j) > 12:
        raise ValueError("Picard number would exceed 20")
    # In each source put its own quotient first. Both maps swap the
    # blocks and double the second source block.
    r = list(i) + [row << 7 for row in j]
    r_prime = list(j) + [row << 7 for row in i]
    return span(r), span(r_prime)


if __name__ == '__main__':
    print('dimension, subspaces, drop counts')
    for k, c in enumerate(counts()):
        print(k, sum(c.values()), sorted(c))
