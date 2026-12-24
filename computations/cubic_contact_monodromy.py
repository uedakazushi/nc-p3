"""Finite monodromy calculations for smooth contact curves of genus seven.

Permutations act on the left, with the 27 classes in lexicographic order.
A tuple has ordered product omega. Positive elementary braid moves suffice
for orbit enumeration because the set of tuples is finite.
"""

from collections import defaultdict
from itertools import product

from cubic_six_points import E, H, dot, weyl_orbit, reflection_permutations, ROOTS


LINES = tuple(sorted(weyl_orbit(E[0])))
ROOT_LIST = tuple(sorted(weyl_orbit(ROOTS[0])))
ID = bytes(range(27))
GENERATORS = tuple(map(bytes, reflection_permutations(LINES)))
REFLECTIONS = tuple(map(bytes, reflection_permutations(LINES, ROOT_LIST)))
ADJ = tuple(frozenset(j for j, b in enumerate(LINES) if dot(a, b) == 1)
            for a in LINES)


def orbit(x, neighbors):
    todo, seen = [x], {x}
    for g in todo:
        for h in neighbors(g):
            if h not in seen:
                todo.append(h)
                seen.add(h)
    return seen


def inv(a):
    b = bytearray(27)
    for i, j in enumerate(a):
        b[j] = i
    return bytes(b)


def mul(a, b):
    return bytes(a[i] for i in b)


def group(gens):
    # A translation table acts entrywise on the 27 images of a permutation.
    tables = [g + bytes(256-27) for g in gens]
    return orbit(ID, lambda a: (a.translate(t) for t in tables))


def generators(elements):
    gs, found = [], {ID}
    for a in sorted(elements):
        if a not in found:
            gs.append(a)
            found = group(gs)
    assert found == set(elements)
    return gs


def rotations():
    return {mul(a, b) for (r, a), (s, b) in product(
        zip(ROOT_LIST, REFLECTIONS), repeat=2) if dot(r, s) == 1}


def infinity(weyl):
    return {g for g in weyl if all(g[i] in neighbors for i, neighbors in enumerate(ADJ))
            and mul(mul(g, g), g) == ID}


def verify_graph():
    for i, neighbors in enumerate(ADJ):
        assert len(neighbors) == 10 and i not in neighbors
        total = tuple(sum(LINES[j][k] for j in neighbors) for k in range(7))
        assert total == tuple(5*(a-b) for a, b in zip(H, LINES[i]))
        for j, neighbors2 in enumerate(ADJ):
            if j != i:
                assert len(neighbors & neighbors2) == (1 if j in neighbors else 5)

    for n, perms in [(2, REFLECTIONS), (3, rotations())]:
        for g in perms:
            pairs = [(i, j) for i, j in enumerate(g) if i != j]
            assert len(pairs) == n*6
            assert all(j not in ADJ[i] for i, j in pairs)


def factorizations(omega, rots):
    # All (a,b,c,d) from (a*b)(c*d) = omega.
    pairs = defaultdict(list)
    for a, b in product(rots, repeat=2):
        pairs[mul(a, b)].append((a, b))
    return {(a, b, c, d)
            for g, first in pairs.items()
            for a, b in first
            for c, d in pairs.get(mul(inv(g), omega), ())}


def moves(v, conjugators):
    for i in range(3):
        a, b = v[i:i+2]
        yield v[:i]+(b, mul(mul(inv(b), a), b))+v[i+2:]
    for c, d in conjugators:
        yield tuple(mul(mul(c, g), d) for g in v)


def census():
    weyl = group(GENERATORS)
    assert len(weyl) == 51840 and len(set(REFLECTIONS)) == 36
    rots = rotations()
    assert len(rots) == 240
    special = infinity(weyl)
    omega = min(special)
    assert len(special) == 80
    assert {mul(mul(g, omega), inv(g)) for g in weyl} == special
    centralizer = {g for g in weyl if mul(g, omega) == mul(omega, g)}
    assert len(centralizer) == 648
    conjugators = [(c, inv(c)) for c in generators(centralizer)]
    todo = factorizations(omega, rots)
    assert len(todo) == 21528
    rows = []
    while todo:
        v = min(todo)
        equivalence = orbit(v, lambda x: moves(x, conjugators))
        assert equivalence <= todo
        todo -= equivalence
        g = group(v)
        sizes = sorted({len({p[i] for p in g}) for i in range(27)})
        assert len(sizes) == 1
        commuting = {x for x in special if all(mul(x, y) == mul(y, x) for y in v)}
        decks = None
        if sizes[0] == 27:
            stabilizer = [x for x in g if x[0] == 0]
            decks = sum(all(x[i] == i for x in stabilizer) for i in range(27))
            if commuting:
                h = min(commuting)
                assert g == {p for p in weyl if mul(p, h) == mul(h, p)}
        rows.append((len(equivalence), len(g), sizes[0], len(commuting), decks))
    return sorted(rows)


if __name__ == "__main__":
    verify_graph()
    print("Incidence and local lines verified")
    print("Tuples, group order, orbit size, commuting cyclic elements, deck order")
    for row in census():
        print(*row)
