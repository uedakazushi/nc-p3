"""Root subsystems of E6 and admissible markings by six points and a pair."""

from collections import Counter, deque
from itertools import combinations


def vector(d, positions):
    return (d,) + tuple(int(i in positions) for i in range(6))


def sign(r):
    return tuple(-a for a in r) if next(a for a in r if a) < 0 else r


def prod(r, s):
    return sum(a*b for a, b in zip(r[1:], s[1:])) - r[0]*s[0]


def difference(i, j):
    return (0,) + tuple(int(k == i) - int(k == j) for k in range(6))


pairs = list(combinations(range(6), 2))
roots = [difference(i, j) for i, j in pairs]
roots += [vector(1, t) for t in combinations(range(6), 3)]
roots += [vector(2, range(6))]


def mirror(r, s):
    b = prod(r, s)
    return sign(tuple(a - b*c for a, c in zip(s, r)))


action = [tuple(roots.index(mirror(r, s)) for s in roots) for r in roots]
generators = [action[roots.index(difference(i, i+1))] for i in range(5)]
generators += [action[15]]


def extend(S, i):
    """Close a root subsystem after adding one root, modulo sign."""
    active = [i]
    fixed = set(S)
    while active:
        a = active.pop()
        if a not in fixed:
            active.extend(action[a][b] for b in fixed if action[a][b] not in fixed)
            fixed.add(a)
    return frozenset(fixed)


def transform(g, S):
    return frozenset(g[i] for i in S)


def orbit(S):
    visited = {S}
    todo = [S]
    while todo:
        T = todo.pop()
        for g in generators:
            U = transform(g, T)
            if U not in visited:
                visited.add(U)
                todo.append(U)
    return visited


def subsystems():
    """One representative per Weyl orbit, plus its size."""
    pending = deque([frozenset()])
    known = set(pending)
    while pending:
        S = pending.popleft()
        conj = orbit(S)
        yield S, len(conj)
        for i in range(len(roots)):
            if i in S:
                continue
            U = extend(S, i)
            if U not in known:
                known.update(orbit(U))
                pending.append(U)


def diagram(S):
    labels = []
    unmarked = set(S)
    while unmarked:
        group = {unmarked.pop()}
        while True:
            extra = {j for j in unmarked if any(prod(roots[i], roots[j]) for i in group)}
            if not extra:
                break
            unmarked.difference_update(extra)
            group.update(extra)
        # The connected simply laced types of rank at most six are
        # distinguished by size except D6 versus A7 (rank seven).
        labels.append({1:'A1', 3:'A2', 6:'A3', 10:'A4', 15:'A5', 21:'A6',
                       12:'D4', 20:'D5', 30:'D6', 36:'E6'}[len(group)])
    return '+'.join(sorted(labels, reverse=True)) or 'smooth'


def markings():
    """For each pair of opposite roots, send it to the distinguished pair."""
    identity = tuple(range(36))
    reps = {35: identity}
    todo = [35]
    while todo:
        a = todo.pop()
        for g in generators:
            b = g[a]
            if b not in reps:
                reps[b] = tuple(reps[a][g[j]] for j in identity)
                todo.append(b)
    return reps


def group_sizes(S):
    unused = set(range(6))
    record = []
    while unused:
        a = min(unused)
        group = [a] + [i for i in sorted(unused) if i != a and pairs.index((a,i)) in S]
        unused.difference_update(group)
        record.append(group)
    return record


def first_order(S):
    groups = group_sizes(S)
    sizes = sorted(map(len, groups))
    m = max(2, sizes[-1])
    if sizes == [2, 2, 2] and 35 in S:
        r = vector(1, [block[0] for block in groups])
        if roots.index(r) in S:
            m = 3
    return m


def summary():
    reps = markings()
    for S, size in subsystems():
        stats = Counter(first_order(transform(g, S)) for g in reps.values())
        yield diagram(S), size, dict(sorted(stats.items()))


if __name__ == '__main__':
    for row in sorted(summary()):
        print(*row)
