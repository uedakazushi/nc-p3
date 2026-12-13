"""Exact finite enumeration for length seven, at most one triple point.

Indices start at zero. A record contains collinear triples of distinct
sites and tangent arrows. A loop at a triple point means contact three.
Only necessary incidence conditions are used here, not realizability.
"""
from itertools import combinations, permutations, product


def triples(candidates):
    """List linear triple systems, never using a pair twice."""
    yield ()
    for j, a in enumerate(candidates):
        for rest in triples([b for b in candidates[j+1:] if len(b & a) < 2]):
            yield (a,) + rest


def projected_degree(ns, lines, arrows, p):
    remaining = set(range(len(ns))) - {p}
    degree = 0
    for line in lines:
        if p in line:
            degree += max(ns[i] for i in line - {p})
            remaining -= line
    target = arrows[p]
    if target == p:
        degree += 1
    elif target == -1:
        degree += ns[p] - 1
    else:
        degree += max(ns[target], ns[p]-1)
        remaining.remove(target)
    return degree + sum((ns[i]+1)//2 if arrows[i] == p else ns[i]
                        for i in remaining)


def forced_plane(ns, lines, arrows):
    incidences = [{i: 1 for i in line} for line in lines]
    for i, j in enumerate(arrows):
        if j >= 0:
            incidences.append({i: 3} if i == j else {i: 2, j: 1})
    for a, b in combinations(incidences, 2):
        if sum(min(a[i], b[i]) for i in a.keys() & b.keys()) == 1:
            # Their span cuts at least five, hence contains all support points.
            if all(n == 1 or (n == 2 and arrows[i] >= 0 and arrows[i] != i)
                   for i, n in enumerate(ns)):
                return True
    return False


def enumerate_cases(ns):
    sites = range(len(ns))
    perms = [p for p in permutations(sites) if tuple(ns[i] for i in p) == ns]
    solutions = set()
    for lines in triples(list(map(set, combinations(sites, 3)))):
        options = []
        for i, n in enumerate(ns):
            choices = [-1]
            if n == 3:
                choices.append(i)
            if n > 1:
                choices += [j for j in sites if i != j and
                            not any({i, j} <= line for line in lines)]
            options.append(choices)
        for arrows in product(*options):
            if any(i != j and j >= 0 and arrows[j] == i
                   for i, j in enumerate(arrows)):
                continue
            if any(projected_degree(ns, lines, arrows, i) > 4 for i in sites):
                continue
            if forced_plane(ns, lines, arrows):
                continue
            solutions.add(min((
                tuple(sorted(tuple(sorted(p[i] for i in a)) for a in lines)),
                tuple(sorted((p[i], p[j]) for i, j in enumerate(arrows) if j >= 0))
            ) for p in perms))
    return sorted(solutions)


if __name__ == "__main__":
    for sizes, count in zip(("322","3211","31111","2221","22111","211111"),
                            (3, 1, 0, 3, 0, 1)):
        records = enumerate_cases(tuple(map(int, sizes)))
        assert len(records) == count
        for lines, arrows in records:
            print(sizes, lines, arrows)
