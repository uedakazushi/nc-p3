"""Hurwitz orbits and separation by ranks of the Prym local monodromy."""
from itertools import combinations, permutations
from functools import cache
from collections import Counter

EDGES = list(combinations(range(5), 2))


def index(i, j):
    return EDGES.index(tuple(sorted((i, j))))


def relabel(p):
    return bytes(index(p[i], p[j]) for i, j in EDGES)


def flip_edge(i, j):
    p = list(range(5))
    p[i], p[j] = p[j], p[i]
    return relabel(p)


FLIPS = [flip_edge(i, j) for i, j in EDGES]
MAPS = [bytes.maketrans(bytes(range(10)), relabel(p)) for p in permutations(range(5))]
FIX = [[p for p in MAPS if p[i] == 0] for i in range(10)]
STAR = bytes((0, 0, 1, 1, 2, 2, 3, 3))


def canonical(t):
    return min(t.translate(p) for p in FIX[t[0]])


def move(t, i):
    a, b = t[i:i+2]
    return t[:i]+bytes((b, FLIPS[b][a]))+t[i+2:]


def rank(a, b):
    return 3 if a == b else 2


def components(t, i):
    # Components outside the annulus are orbits of the even subgroup
    # of the remaining six transpositions.
    def trans(a, x):
        u, v = EDGES[a]
        return u+v-x if x in (u, v) else x

    rem = t[:i]+t[i+2:]
    unseen = set(range(5))
    v = 0
    while unseen:
        queue = [unseen.pop()]
        v += 1
        while queue:
            x = queue.pop()
            for a in rem:
                y = trans(rem[0], trans(a, x))
                if y in unseen:
                    unseen.remove(y)
                    queue.append(y)
    return v


@cache
def graph():
    first = canonical(STAR)
    verts, numbers, arrows = [first], {first: 0}, []
    for t in verts:
        steps = []
        for i in range(7):
            u = canonical(move(t, i))
            if u not in numbers:
                numbers[u] = len(verts)
                verts.append(u)
            steps.append(numbers[u])
        arrows.append(steps)
    return verts, arrows


def colors(seq):
    ids = {}
    return [ids.setdefault(t, len(ids)) for t in seq]


def distinguish():
    verts, arrows = graph()
    c = colors(tuple(rank(a, b) for a, b in zip(t, t[1:])) for t in verts)
    counts = [max(c)+1]
    while counts[-1] < len(verts):
        d = colors((x, tuple(c[j] for j in step)) for x, step in zip(c, arrows))
        if max(d) == max(c):
            break
        c = d
        counts.append(max(c)+1)
    return counts


if __name__ == '__main__':
    v, a = graph()
    print('vertices:', len(v))
    print('local ranks at first pair:', sorted(Counter(rank(t[0], t[1]) for t in v).items()))
    print('separated by braid moves:', distinguish())
