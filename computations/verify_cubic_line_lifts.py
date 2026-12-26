"""Ternary lifts of the 27 lines of a pencil with group of order 648.

Run python3 computations/verify_cubic_line_lifts.py. The 27 characters of
the marked lattice are evaluated on LINES in cubic_contact_monodromy.
All operations on lift coordinates are over the field of three elements.
"""

from collections import Counter
from functools import lru_cache
from itertools import product

from cubic_contact_monodromy import (
    GENERATORS, H, ID, LINES, REFLECTIONS, ROOT_LIST, group, inv, mul, orbit,
)
from cubic_six_points import E, dot

PAIRS = (
    ((0, -1, 0, 1, 0, 0, 0), (0, 0, -1, 1, 0, 0, 0)),
    ((-1, 0, 0, 1, 1, 1, 0), (0, 0, -1, 0, 0, 1, 0)),
    ((-1, 0, 1, 0, 0, 1, 1), (0, -1, 0, 0, 0, 0, 1)),
    ((-1, 0, 0, 1, 1, 0, 1), (0, 0, -1, 0, 1, 0, 0)),
)
F = range(3)
ZERO = bytes(27)


def word():
    def reflection(r):
        return REFLECTIONS[ROOT_LIST.index(r)]
    return tuple(mul(reflection(x), reflection(y)) for x, y in PAIRS)


def total(permutations):
    value = ID
    for g in permutations:
        value = mul(value, g)
    return value


def free_rotation(g):
    return mul(mul(g, g), g) == ID and all(
        dot(LINES[i], LINES[j]) == 1 for i, j in enumerate(g)
    )


@lru_cache(None)
def central_elements():
    finite = word()
    return frozenset(
        g for g in group(finite) if free_rotation(g)
        and all(mul(g, s) == mul(s, g) for s in finite)
    )


def add(x, y):
    return bytes((a + b) % 3 for a, b in zip(x, y))


def sub(x, y):
    return bytes((a - b) % 3 for a, b in zip(x, y))


def linear(g, x):
    return bytes(x[j] for j in inv(g))


def hom(t):
    return bytes(sum(a*b for a, b in zip(t, v)) % 3 for v in LINES)


@lru_cache(None)
def characters():
    return {hom(t): sum(a*b for a, b in zip(t, H)) % 3
            for t in product(F, repeat=7)}


@lru_cache(None)
def kernel():
    return frozenset(x for x, level in characters().items() if not level)


def supported(g):
    fixed = [i for i, j in enumerate(g) if i == j]
    return {x for x in kernel() if all(x[i] == 0 for i in fixed)}


def normal_form_size():
    # Simultaneous relabelling by an arbitrary homomorphism on the
    # lattice. Its value on h need not vanish.
    return len({tuple(sub(x, linear(g, x)) for g in word()[:3])
                for x in characters()})


def span(values):
    space = {ZERO}
    for x in values:
        if x not in space:
            space |= {add(y, x) for y in space} | {sub(y, x) for y in space}
    return space


def translation_summary():
    finite = word()
    w = min(central_elements())
    image = {sub(x, linear(w, x)) for x in kernel()}
    rows = Counter()
    for z in supported(finite[-1]) - {ZERO}:
        vectors = orbit(z, lambda x: (linear(g, x) for g in finite[:3]))
        space = span(vectors)
        rows[linear(w, z) == z, len(vectors), len(space), space == image] += 1
    return rows


def move_six(g, indices):
    return tuple(sorted(g[i] for i in indices))


@lru_cache(None)
def sixes():
    first = tuple(sorted(LINES.index(e) for e in E))
    return tuple(sorted(orbit(first, lambda x: (move_six(g, x) for g in GENERATORS))))


def normalize(x):
    # Quotient by simultaneous deck transformations on all six points.
    return bytes((a - x[0]) % 3 for a in x)


@lru_cache(None)
def levels():
    return {normalize(x): level for x, level in characters().items()}


def permutations(z):
    six = sixes()
    index = {x: i for i, x in enumerate(six)}
    points = sorted(levels())
    pos = {x: i for i, x in enumerate(points)}
    n = len(points)
    result = []
    for g, t in zip(word(), (ZERO, ZERO, ZERO, z)):
        lines = [index[move_six(g, x)] for x in six]
        lifts = [pos[normalize(add(t, linear(g, x)))] for x in points]
        assert all(levels()[points[j]] == levels()[points[k]]
                   for j, k in enumerate(lifts))
        result.append([n*i+j for i in lines for j in lifts])
    return result


def component_table(z):
    """Orbits by lifted anticanonical class, degrees and genera."""
    gens = permutations(z)
    size = len(gens[0])
    branches = gens + [[gens[0][gens[1][gens[2][gens[3][i]]]] for i in range(size)]]
    assert all(g[g[g[i]]] == i for g in branches for i in range(size))
    todo = set(range(size))
    rows = Counter()
    points = sorted(levels())
    while todo:
        block = orbit(next(iter(todo)), lambda a: (g[a] for g in gens))
        todo -= block
        fixed = tuple(sum(g[i] == i for i in block) for g in branches)
        d = len(block)
        genus = 1 - d + sum((d - f)//3 for f in fixed)
        level = levels()[points[next(iter(block)) % len(points)]]
        rows[level, d, genus, tuple(sorted(fixed[:4])), fixed[4]] += 1
    return rows


def census():
    w = min(central_elements())
    reps = {}
    for z in sorted(supported(word()[-1]) - {ZERO}):
        reps.setdefault(linear(w, z) == z, z)
    return {flag: component_table(z) for flag, z in reps.items()}


if __name__ == "__main__":
    print("Lift translations", translation_summary())
    for fixed_character, result in census().items():
        print("Invariant character", fixed_character)
        for row, count in sorted(result.items()):
            print(row, count)
