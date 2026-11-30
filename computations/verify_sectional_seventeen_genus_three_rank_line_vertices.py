"""All pairings of the eight multiplicities of the three movable pencils."""

from itertools import combinations, product


def profiles(degree, is_double=False):
    labels = set(range(8))
    if is_double:
        for double in labels:
            for zeros in combinations(labels-{double}, 2):
                yield tuple(2 if i == double else int(i not in zeros) for i in range(8))
    else:
        for ones in combinations(labels, 3 if degree == 2 else 7):
            yield tuple(int(i in ones) for i in range(8))


types = [(2, tuple(profiles(2))), (3, tuple(profiles(3))), (3, tuple(profiles(3, True)))]
maxima = []
for index, (d, first) in enumerate(types):
    row = []
    for other, (e, second) in enumerate(types):
        best = 0
        # Permutation invariance lets the first tuple be fixed.
        x = first[0]
        for y in second:
            intersection = d*e-sum(a*b for a, b in zip(x, y))
            best = max(best, intersection)
            if intersection < 5:
                continue
            assert intersection == 5
            if (index, other) == (2, 2):
                assert not any(a == b == 0 for a, b in zip(x, y))
                assert all(min(a, b) == 0 for a, b in zip(x, y) if max(a, b) == 2)
            else:
                assert {index, other} == {0, 2}
                conic, cubic = (x, y) if index == 0 else (y, x)
                assert sorted(b for a, b in zip(conic, cubic) if a) == [0, 0, 1]
        row.append(best)
    maxima.append(row)
assert maxima == [[4, 4, 5], [4, 3, 4], [5, 4, 5]]

# At a node the endpoint is outside the three old points on the root line.
root, endpoint = (0, 1, 2), 5
survivors = 0
for conic, cubic in product(types[0][1], types[2][1]):
    if 6-sum(a*b for a, b in zip(conic, cubic)) != 5:
        continue
    if (cubic[endpoint] or sum(cubic[i] for i in root) != 3 or
            conic[endpoint]+2-sum(conic[i] for i in root) > 1):
        continue
    assert conic[endpoint] == 1
    assert sorted(cubic[i] for i in root if conic[i]) == [0, 1]
    assert [cubic[i] for i in root if not conic[i]] == [2]
    survivors += 1
assert survivors == 6
print("PASS: pair intersection bounds, endpoint obstruction and unique nodal weight pattern")
