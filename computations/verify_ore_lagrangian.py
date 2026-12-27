"""Binary discriminant of a six-line double plane and the Gale operation.

Edges are encoded by bits in lexicographic order. For an even subgraph,
the word f represents the discriminant class of the half-sum of its edges.
The check of the plane transformation uses the full sixteen coordinates
(H and all exceptional curves), before reducing modulo the six half-stars.
"""
from functools import cache
from itertools import combinations, permutations

VERTICES = tuple(range(6))
EDGES = tuple(combinations(VERTICES, 2))
BITS = {edge: 1 << i for i, edge in enumerate(EDGES)}
FULL = (1 << len(EDGES)) - 1
H = FULL + 1
STARS = tuple(sum(BITS[e] for e in EDGES if v in e) for v in VERTICES)
GLUE = {0}
for star in STARS:
    GLUE |= {word ^ (H | star) for word in GLUE}
CUTS = {word for word in GLUE if not word & H}


def parity(bits):
    return bits.bit_count() % 2


def is_cycle(f):
    return all(not parity(f & s) for s in STARS)


@cache
def reduce_word(f):
    return min(f ^ g for g in GLUE)


CYCLES = tuple(f for f in range(H) if is_cycle(f))
CLASSES = tuple(sorted({reduce_word(f) for f in CYCLES}))
CHAR = reduce_word(FULL ^ STARS[0])


def quotient(f):
    """Map an even-weight cycle to the symplectic quotient."""
    return min(reduce_word(f), reduce_word(f ^ CHAR))


def matchings(vertices=VERTICES):
    if not vertices:
        yield 0
        return
    i = vertices[0]
    for j in vertices[1:]:
        tail = tuple(v for v in vertices[1:] if v != j)
        for m in matchings(tail):
            yield BITS[i, j] | m


MATCHINGS = tuple(matchings())


def lagrangians():
    return {e: frozenset(quotient(FULL ^ m) for m in MATCHINGS if BITS[e] & m)
            for e in EDGES}


def permutation_edges(p):
    return tuple(BITS[tuple(sorted((p[i], p[j])))] for i, j in EDGES)


def on_word(edges, f):
    return sum(bit for i, bit in enumerate(edges) if f & (1 << i))


def central(f):
    return reduce_word(f ^ CHAR if parity(f) else f)


def gale_edges(m):
    """Pull back a target exceptional curve from the reciprocal plane.

    The Gale labels on the target exchange the two endpoints in each pair.
    At a center the exceptional curve pulls back to the opposite side.
    """
    p = list(VERTICES)
    for i, j in EDGES:
        if m & BITS[i, j]:
            p[i], p[j] = j, i
    return tuple((H | (m ^ bit)) if bit & m else bit
                 for bit in permutation_edges(p))


def gale(images, f):
    word = 0
    for i, bit in enumerate(images):
        if f & (1 << i):
            word ^= bit
    return reduce_word(word)


def all_actions():
    for p in permutations(VERTICES):
        edges = permutation_edges(p)
        perm = tuple(reduce_word(on_word(edges, f)) for f in CLASSES)
        yield perm, tuple(central(f) for f in perm)


if __name__ == "__main__":
    print("cycles, classes, characteristic", len(CYCLES), len(CLASSES), CHAR)
    print("matchings, Lagrangians", len(MATCHINGS), len(set(lagrangians().values())))
    print("permutations with both lifts", len({a for pair in all_actions() for a in pair}))
    print("Gale on the discriminant", all(
        gale(gale_edges(m), f) == central(f) for m in MATCHINGS for f in CLASSES
    ))
