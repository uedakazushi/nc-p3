"""Enumerate all quintic profiles with one additional simple input center."""
from itertools import combinations_with_replacement, product

profiles = set()
for doubles, triples in product(range(4), range(2)):
    singles = 12-4*doubles-9*triples
    if singles < 0:
        continue
    candidates = []
    for count in (singles, doubles, triples):
        candidates.append([row for row in combinations_with_replacement(range(5), count)
                           if sum(m*m for m in row) <= 16])
    for rows in product(*candidates):
        if sum(n*sum(row) for n, row in enumerate(rows, 1)) != 13:
            continue
        if sum(m*m for row in rows for m in row) != 16:
            continue
        twice_genus = sum(map(sum, rows))-4
        if twice_genus in (0, 2, 4, 6):
            profiles.add((*rows, twice_genus//2))

assert profiles == {((0, 1, 1, 1), (2, 3), (), 2),
                    ((0, 1, 1, 1, 1, 1, 1, 1), (3,), (), 3)}
for multiplicity in range(1, 6):
    for genus in range(6-multiplicity):
        assert 10-multiplicity-2*genus >= multiplicity
print("Triple-kernel inequality and both additional-center quintic profiles verified.")
