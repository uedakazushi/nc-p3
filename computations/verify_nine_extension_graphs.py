"""Exact search on four partial matchings. Degrees 0 through 4 are allowed.

The only relabelling reduction is on colors 0,1. Numbers in the output
count completions on the chosen representatives, not isomorphism classes.
"""
from collections import Counter
from itertools import combinations
from math import comb, factorial

V = tuple(range(9))


def pairings(vertices):
    if not vertices:
        yield ()
        return
    a, *tail = vertices
    for i, b in enumerate(tail):
        for rest in pairings(tail[:i] + tail[i+1:]):
            yield ((a, b),) + rest


def matching(edges):
    m = [-1] * 9
    for a, b in edges:
        assert a != b and m[a] == m[b] == -1
        m[a], m[b] = b, a
    return tuple(m)


def completions(required=()):
    used = set(sum(required, ()))
    for n in (3, 4):
        k = 2 * (n - len(required))
        if k >= 0:
            for extra in combinations(sorted(set(V) - used), k):
                for pairs in pairings(extra):
                    yield matching(required + pairs)


def code(pair):
    # For each component, try every root. Number the discovered vertices
    # in breadth-first order, scanning the two colors in their fixed order.
    def rooted(x):
        order = [x]
        table = []
        for u in order:
            for m in pair:
                v = m[u]
                if v != -1 and v not in order:
                    order.append(v)
                table.append(-1 if v == -1 else order.index(v))
        return tuple(table), order

    remaining = set(V)
    parts = []
    while remaining:
        _, component = rooted(min(remaining))
        remaining.difference_update(component)
        parts.append(min(rooted(v)[0] for v in component))
    return tuple(sorted(parts))


def disjoint(ms):
    return all(len(row := [m[v] for m in ms if m[v] != -1]) == len(set(row))
               for v in V)


def required(middle, outer):
    return tuple((outer[x], outer[y]) for x, y in enumerate(middle)
                 if 0 <= x < y and outer[x] != -1 and outer[y] != -1)


def propagate(ms):
    for i in range(4):
        for j in ((i+1) % 4, (i-1) % 4):
            if any(ms[(i+2) % 4][a] != b for a, b in required(ms[i], ms[j])):
                return False
    return True


def connected(graph, root):
    found = {root}
    todo = [root]
    while todo:
        for y in graph[todo.pop()] - found:
            found.add(y)
            todo.append(y)
    return found


def inspect(ms):
    adj = [{m[v] for m in ms if m[v] != -1} for v in V]
    ext = [{ms[j][m[v]] for i, m in enumerate(ms) if m[v] != -1
            for j in ((i-1) % 4, (i+1) % 4) if ms[j][m[v]] != -1} for v in V]
    if any(len(ext[v]) > 2 or ext[v] & adj[v] for v in V):
        return None
    d = list(map(len, adj))
    sig = ''.join(map(str, sorted(d)))
    edges = {tuple(sorted((d[v], d[u]))) for v in V for u in adj[v]}
    if sig == '123333333':
        high = {v for v in V if d[v] >= 2}
        assert all(len(ext[v]) == 2 for v in high)
        assert connected(ext, min(high)) == high
        assert all(len(adj[v] & high) >= 2 for v in high if d[v] == 3)
        assert (2, 3) in edges
    elif sig in ('003333444', '113333444'):
        assert (3, 4) in edges and edges <= {(3, 4), (1, 1)}
    elif sig == '044444444':
        for v in V:
            if d[v] == 4:
                side = connected(ext, v)
                assert len(side) == 4 and all(len(ext[u]) == 2 for u in side)
                assert side | adj[v] == {u for u in V if d[u] == 4}
    else:
        raise AssertionError((sig, ms))
    return sig


def check_reps(reps):
    # Independently count labelled pairs by orbit sizes. A component is
    # an alternating path, an isolated point, or an even alternating cycle.
    totals = Counter()
    for parts, (a, b) in reps.items():
        stabilizer = 1
        for table, multiplicity in Counter(parts).items():
            n = len(table) // 2
            if -1 not in table:
                order = n
            else:
                order = 2 if n % 2 == 0 else 1
            stabilizer *= factorial(multiplicity) * order ** multiplicity
        u, v = (sum(i < y for i, y in enumerate(m)) for m in (a, b))
        totals[u, v] += factorial(9) // stabilizer
    print(sorted(totals.items()))
    # Inclusion-exclusion for forbidden edges of the first matching.
    def ways(n, k):
        return factorial(n) // (factorial(n - 2*k) * 2**k * factorial(k))
    for u in (3, 4):
        for v in (3, 4):
            assert totals[u, v] == ways(9, u) * sum(
                (-1)**i * comb(u, i) * ways(9-2*i, v-i)
                for i in range(min(u, v)+1))


def count():
    reps = {}
    choices = list(completions())
    assert len(choices) == 84 * 15 + 9 * 105
    for n in (3, 4):
        a = matching(tuple((2*i, 2*i+1) for i in range(n)))
        for b in choices:
            if disjoint((a, b)):
                reps.setdefault(code((a, b)), (a, b))
    check_reps(reps)
    result = Counter()
    for a, b in reps.values():
        for c in completions(required(a, b)):
            if not disjoint((a, b, c)):
                continue
            if any(a[u] != v for u, v in required(c, b)):
                continue
            forced = tuple(sorted({tuple(sorted(pair))
                                   for outer in (a, c) for pair in required(b, outer)}))
            if len(set(sum(forced, ()))) != 2 * len(forced):
                continue
            for d in completions(forced):
                ms = a, b, c, d
                if disjoint(ms) and propagate(ms):
                    sig = inspect(ms)
                    if sig:
                        result[sig] += 1
    assert len(reps) == 31
    assert result == {"003333444": 1, "044444444": 1,
                      "113333444": 4, "123333333": 10}
    print(len(reps), sorted(result.items()))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('assertions must be enabled')
    count()
