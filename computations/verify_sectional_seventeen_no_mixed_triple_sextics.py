"""Enumerate sextic profiles and check the dual-cycle obstruction."""
from itertools import combinations_with_replacement, product

profiles = set()
for extra, doubles, triples in product(range(2), range(4), range(2)):
    singles = 12-4*doubles-9*triples
    if singles < 0 or not doubles:
        continue
    candidates = []
    for weight, count in enumerate((singles, doubles, triples), 1):
        candidates.append([r for r in combinations_with_replacement(range(6), count)
                           if sum(x*x for x in r) <= 28-extra and weight*sum(r) <= 17])
    for rows in product(*candidates):
        twice_genus = sum(map(sum, rows))+extra-8
        if 2 not in rows[1] or twice_genus not in (0, 2, 4, 6, 8):
            continue
        if sum(n*sum(r) for n, r in enumerate(rows, 1)) != 17:
            continue
        if sum(x*x for r in rows for x in r) == 28-extra:
            profiles.add((extra, *rows, twice_genus//2))
assert profiles == {(0, (1,1,2,3), (2,3), (), 2),
                    (1, (1,1,1,2,2,2,2,2), (2,), (), 4),
                    (1, (1,1,1,2), (2,4), (), 2)}
assert [1-2*m+2*n for n, m in [(2,2), (1,1), (1,2), (0,1)]] == [1, 1, -1, -1]
assert -3 + 2*6 - 2*4 == 1 and 6-2*5 < 0
print("All mixed sextic profiles and the dual-cycle line obstruction verified.")
