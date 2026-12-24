"""Geiser data on weak del Pezzo surfaces of degree two.

A subsystem is a sorted tuple of positive root indices. All reflections
act on unoriented root lines. Inside each subsystem the signs in ROOTS
specify the positive system; the blow-down classes are oriented.
"""

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
from math import factorial, prod

from nodal_geiser import H, LINES, ROOTS, dot, letter_actions, orbit, orient, reflect


INDEX = {v: i for i, v in enumerate(ROOTS)}
REFLECTIONS = tuple(tuple(INDEX[orient(reflect(v, w))] for v in ROOTS) for w in ROOTS)
SUM = {(i, j): INDEX.get(tuple(x+y for x, y in zip(u, v)))
       for i, u in enumerate(ROOTS) for j, v in enumerate(ROOTS)}
PAIR = {v: tuple(dot(v, r) for r in ROOTS) for v in LINES}


def adjoin(frame, i):
    """Close under reflections. On two nonorthogonal distinct root lines
    of a simply laced system either reflection gives the same third line.
    """
    indices = set(frame)
    add = [i]
    for a in add:
        if a not in indices:
            indices.add(a)
            add.extend(REFLECTIONS[a][b] for b in indices if REFLECTIONS[a][b] not in indices)
    return tuple(sorted(indices))


@lru_cache(maxsize=1)
def systems():
    generators = tuple(letter_actions())
    found = {()}
    work = [((), 1)]
    for frame, _ in work:
        for i in range(len(ROOTS)):
            if i in frame:
                continue
            candidate = adjoin(frame, i)
            if candidate in found:
                continue
            block = orbit(candidate, generators)
            assert not found.intersection(block)
            work.append((min(block), len(block)))
            found.update(block)
    return tuple(work)


def simple(frame):
    return tuple(sorted(set(frame)-{SUM[i, j] for i in frame for j in frame}))


def components(diagram):
    nodes = set(diagram)
    while nodes:
        pending = [min(nodes)]
        out = []
        for i in pending:
            if i not in nodes:
                continue
            nodes.remove(i)
            out.append(i)
            pending.extend(j for j in nodes if dot(ROOTS[i], ROOTS[j]))
        yield tuple(sorted(out))


def type_of(block):
    deg = {i: sum(i != j and dot(ROOTS[i], ROOTS[j]) != 0 for j in block) for i in block}
    n = len(block)
    assert all(dot(ROOTS[i], ROOTS[j]) in (0, 1) for i, j in combinations(block, 2))
    assert sum(deg.values()) == 2*(n-1)
    if max(deg.values()) <= 2:
        return 'A'+str(n)
    center, = [i for i in block if deg[i] >= 3]
    arms = sorted(len(s) for s in components(set(block)-{center}))
    if arms[:2] == [1, 1]:
        assert len(arms) == 3
        return 'D'+str(n)
    assert arms in ([1, 2, 2], [1, 2, 3])
    return 'E'+str(n)


def typelist(diagram):
    return tuple(sorted(type_of(block) for block in components(diagram)))


def weyl_order(types):
    def order(t):
        n = int(t[1])
        if t[0] == 'A':
            return factorial(n+1)
        if t[0] == 'D':
            return 2**(n-1)*factorial(n)
        return {'E6': 51840, 'E7': 2903040}[t]
    return prod(map(order, types))


def exceptionals():
    for n in (1, 2):
        for v in combinations(range(1, 8), n):
            e = tuple(int(i in v) if n == 1 else int(i == 0)-int(i in v)
                      for i in range(8))
            yield e
            yield tuple(a-b for a, b in zip(H, e))


def dominant(v, diagram):
    while True:
        for i in diagram:
            if dot(v, ROOTS[i]) < 0:
                v = reflect(v, ROOTS[i])
                break
        else:
            return v


def deck(v, diagram):
    return dominant(tuple(dot(v, H)*a-b for a, b in zip(H, v)), diagram)


def branch_lines(diagram):
    return sum(deck(e, diagram) == e for e in exceptionals()
               if all(dot(e, ROOTS[i]) >= 0 for i in diagram))


def clusters(line, diagram):
    contracted = [i for i in diagram if PAIR[line][i] == 0]
    types = typelist(contracted)
    assert all(t[0] == 'A' for t in types)
    lengths = tuple(sorted((int(t[1])+1 for t in types), reverse=True))
    assert sum(lengths) <= 7
    return lengths


@dataclass(frozen=True)
class Row:
    types: tuple
    lines: int
    orbit_size: int
    histogram: tuple
    total: int
    weight: int


def analyse(frame, size):
    diagram = simple(frame)
    types = typelist(diagram)
    assert all(REFLECTIONS[i][j] in frame for i in frame for j in frame)
    group = weyl_order(types)
    assert weyl_order(('E7',)) % (size*group) == 0
    lines = branch_lines(diagram)
    if types == ('A1',)*7:
        assert lines == 7  # impossible for a plane quartic
        return Row(types, lines, size, (), 0, 0)
    admissible = {v for v in LINES if all(0 <= PAIR[v][i] <= 1 for i in frame)}
    histogram = Counter()
    weight = 0
    for v in sorted(admissible):
        other = deck(v, diagram)
        assert other != v and other in admissible and deck(other, diagram) == v
        if v > other:
            continue
        lengths = clusters(v, diagram)
        assert lengths == clusters(other, diagram)
        histogram[lengths] += 1
        stabilizer = prod(factorial(k) for k in lengths)
        assert group % stabilizer == 0
        weight += group//stabilizer
    assert 2*sum(histogram.values()) == len(admissible)
    assert 2*weight == sum(all(abs(p[i]) <= 1 for i in frame) for p in PAIR.values())
    return Row(types, lines, size, tuple(sorted(histogram.items())),
               sum(histogram.values()), weight)


@lru_cache(maxsize=1)
def enumeration():
    rows = tuple(analyse(v, n) for v, n in systems())
    assert len({(r.types, r.lines) for r in rows}) == len(rows) == 47
    assert sum(r.orbit_size for r in rows) == 107911
    for r in rows:
        rank = sum(int(t[1]) for t in r.types)
        assert bool(r.total) == (rank <= 6 and 'E6' not in r.types)
    return rows


def table_row(row):
    counts = Counter(row.types)
    label = '+'.join((str(n) if n > 1 else '')+a+'_'+b for (a, b), n in sorted(counts.items()))
    def fmt(lengths, number):
        tag = ''.join(map(str, lengths)) or '-'
        return tag+':'+str(number)
    hist = r',\ '.join(fmt(*item) for item in row.histogram)
    return ' & '.join(map(str, [label or '0', row.lines, row.orbit_size, row.total,
                                 row.weight, hist or r'\varnothing']))+r'\\'


if __name__ == '__main__':
    for result in enumeration():
        if result.lines <= 4:
            print(table_row(result))
