"""Six Weierstrass points and the congruence kernel on the period-one choices."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product

EDGES = tuple(combinations(range(6), 2))
QUADS = tuple((a, b) for a, b in combinations(EDGES, 2) if set(a).isdisjoint(b))
# Classes {i,5} in the quotient of even subsets by the total set.
VECTORS = (1, 2, 4, 8, 15, 0)
SYM = tuple(combinations_with_replacement(range(4), 2))


def vector(pair):
    i, j = pair
    return VECTORS[i] ^ VECTORS[j]


def quad(pair, other):
    return frozenset(tuple(sorted(ij)) for ij in product(pair, other))


def binary_span(rows):
    space = {0}
    for row in rows:
        space |= {x ^ row for x in space}
    return space


def cycle_data():
    cycles = {quad(a, b) for a, b in QUADS}
    words = [sum(1 << EDGES.index(e) for e in c) for c in cycles]
    counts = Counter(e for c in cycles for e in c)
    return len(cycles), len(binary_span(words)), Counter(counts.values())


def bilinear(form, x, y):
    return sum(((x >> i) & (y >> j) & 1) ^
               (int(i != j) & (x >> j) & (y >> i))
               for k, (i, j) in enumerate(SYM) if form & (1 << k)) % 2


OMEGA = sum(1 << k for k, (i, j) in enumerate(SYM) if i != j)


def flip(form):
    return sum(bilinear(form, vector(a), vector(b)) << k
               for k, (a, b) in enumerate(QUADS))


def action():
    signs = {form: flip(form) for form in range(1 << len(SYM))}
    kernel = {form for form, word in signs.items() if not word}
    return kernel, len(set(signs.values()))


def collisions():
    residues, inertia = [], []
    for edge in EDGES:
        u = [bilinear(OMEGA, 1 << j, vector(edge)) for j in range(4)]
        square = sum((u[i]*u[j]) << k for k, (i, j) in enumerate(SYM))
        word = sum(int(edge in quad(a, b)) << k for k, (a, b) in enumerate(QUADS))
        residues.append(word ^ flip(square))
        inertia.append(square)
    return set(residues), len(binary_span(inertia))


if __name__ == "__main__":
    print(cycle_data(), action(), collisions())
