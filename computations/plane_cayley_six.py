"""The Geiser quotient of plane markings and the six bitangent contact sets."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations

H = (3, -1, -1, -1, -1, -1, -1, -1)
LINE = (1, 0, 0, 0, 0, 0, 0, 0)
E = tuple(tuple(int(j == i) for j in range(8)) for i in range(1, 8))
INDICES = range(7)
TRIPLES = tuple(combinations(INDICES, 3))
PAIRS = tuple(combinations(INDICES, 2))


def sub(x, y, z=(0,)*8):
    return tuple(a-b-c for a, b, c in zip(x, y, z))


def bitangent(e):
    return min(e, sub(H, e))


def vertex(es):
    return frozenset(map(bitangent, es))


def change(h, es, triple):
    new = list(es)
    for i in triple:
        j, k = [l for l in triple if l != i]
        new[i] = sub(h, es[j], es[k])
    line = tuple(2*a-sum(es[i][j] for i in triple) for j, a in enumerate(h))
    return line, tuple(new)


def contacts(h, es, pair):
    j, k = pair
    return vertex([sub(h, es[j], es[k])]+[e for i, e in enumerate(es) if i not in pair])


@cache
def incidence():
    root = vertex(E)
    planes = {root: (LINE, E)}
    todo = [root]
    six = defaultdict(set)
    while todo:
        v = todo.pop()
        h, es = planes[v]
        for pair in PAIRS:
            six[contacts(h, es, pair)].add(v)
        for t in TRIPLES:
            a, w = change(h, es, t)
            u = vertex(w)
            if u not in planes:
                planes[u] = a, w
                todo.append(u)
    return planes, dict(six)


@cache
def graph():
    planes, six = incidence()
    edges = {v: Counter() for v in planes}
    for block in six.values():
        for u, v in combinations(block, 2):
            edges[u][v] += 1
            edges[v][u] += 1
    return edges


def distances():
    adj = graph()
    root = vertex(E)
    result = {root: 0}
    todo = [root]
    for x in todo:
        for y in adj[x]:
            if y not in result:
                result[y] = result[x]+1
                todo.append(y)
    return result


if __name__ == '__main__':
    p, w = incidence()
    print('plane markings, contact sets:', len(p), len(w))
    print('contact sets per neighbor:', Counter(graph()[vertex(E)].values()))
    print('distances:', Counter(distances().values()))
