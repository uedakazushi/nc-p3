"""Exact singular configuration and branch incidences for the marked Igusa sextic."""
from collections import Counter, defaultdict
from itertools import combinations, product

from sympy import Rational, expand, symbols


def identity():
    """Compare the Segre equation and its local fourth-order tangent expression."""
    r = symbols("r0:5")
    a, b, c, _, _ = [x**2 for x in r]
    d = symbols("d")
    m, n, p = r[:3]
    v = 1 - (a + b + c) / 2
    face = (m + n + p) * (-m + n + p) * (m - n + p) * (m + n - p)
    local = 1 + sum((q - 1)**3 for q in (a, b, c)) + (v+d)**3 + (v-d)**3
    p2, p4, p6 = (sum(x**k for x in r) for k in (2, 4, 6))
    x = p2 / 4
    segre = x**3 + sum((z**2 - x)**3 for z in r)
    return (expand(local - Rational(3, 2)*v*(4*d**2+face) - 3*a*b*c),
            expand(8*segre - (8*p6 - 6*p2*p4 + p2**3)))


def sextic_incidence():
    """Recover the twin classes from the lines connecting disjoint supports."""
    vertices = []
    for i, j in combinations(range(5), 2):
        for s in (1, -1):
            vertices.append(tuple((m == i) + s*(m == j) for m in range(5)))
    near = defaultdict(set)
    crossings = Counter()
    for x, y in combinations(vertices, 2):
        if any(a*b for a, b in zip(x, y)):
            continue
        near[x].add(y)
        near[y].add(x)
        for s in (1, -1):
            z = tuple(a + s*b for a, b in zip(x, y))
            crossings[min(z, tuple(-t for t in z))] += 1
    twins = Counter(frozenset(y) for y in near.values())
    return (sum(map(len, near.values()))//2, Counter(map(len, near.values())),
            Counter(crossings.values()), Counter(twins.values()))


def branch_flats():
    """Generate all closed intersections by equality patterns on P1.

    Values 0, 1, 2 denote the constants, and 3, 4, 5 distinct free labels.
    A closed flat has the largest dimension among strata with its incidence set.
    """
    dim = {}
    for l, s, t in product(range(6), repeat=3):
        pairs = [(l, 0), (l, 1)]
        for z in (s, t):
            pairs.extend((z, b) for b in (0, 1, 2, l))
        inside = frozenset(i for i, (x, y) in enumerate(pairs) if x == y)
        dim[inside] = max(dim.get(inside, -1), len({l, s, t} - {0, 1, 2}))
    return {k: [f for f, d in dim.items() if d == k] for k in range(4)}


def branch_change():
    """Blow up the two fivefold points, the isolated fourfold and the triple curves."""
    flats = branch_flats()
    triple = [c for c in flats[1] if len(c) == 3]
    points = [p for p in flats[0] if len(p) >= 4 and
              not (len(p) == 4 and any(c < p for c in triple))]
    # Remaining transverse intersections with a triple curve, including new
    # odd exceptional planes over points lying on that curve.
    transverse = [sum(c < p and (p not in points or len(p) % 2 == 1)
                      for p in flats[0]) for c in triple]
    pairs = sum(len(c) == 2 for c in flats[1])
    triples = sum(len(p) == 3 for p in flats[0])
    e_div = 4 * len(flats[2])
    for p in points:
        e_div += len(p)
        if len(p) % 2:
            pairs += len(p)
            triples += sum(c < p and len(c) == 2 for c in flats[1])
            e_div += 3
    for t in transverse:
        pairs += 3 + t
        triples += 3*t
        e_div += 4 + t
    e_div += triples
    blowups = len(points) + len(triple) + pairs
    e_base = 8 + 2*blowups
    return (Counter(map(len, points)), sorted(transverse), pairs, triples,
            e_base, e_div, 2*e_base - e_div, 3 + blowups)


if __name__ == "__main__":
    print(identity())
    print(sextic_incidence())
    print(branch_change())
