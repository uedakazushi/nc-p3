"""Check the ten-centre counts for two exterior conics on the resolved quadric cone."""
from itertools import combinations, combinations_with_replacement, product


def subsets_of_weight(weights, size):
    return [frozenset(i for i, used in enumerate(mask) if used)
            for mask in product([False, True], repeat=len(weights))
            if sum(w for w, used in zip(weights, mask) if used) == size]


candidate_counts = {}
for n in range(1, 11):
    for lengths in combinations_with_replacement(range(1, 11), n):
        if sum(lengths) != 10:
            continue
        chains = sum(w >= 2 for w in lengths)
        if chains < 3:
            continue
        conics = subsets_of_weight(lengths, 6)
        axes = subsets_of_weight(lengths, 3)
        weight = lambda ids: sum(lengths[i] for i in ids)
        for first, second in combinations(conics, 2):
            if weight(first & second) != 2:
                continue
            assert weight(first | second) == 10
            assert all(weight(axis & first) != 2 or weight(axis & second) != 2
                       for axis in axes)
            candidate_counts[chains] = candidate_counts.get(chains, 0) + 1
assert set(candidate_counts) == {3, 4, 5}
print("No degree-two axis with the required two intersections for s=3,4,5.")

indices = set(range(1, 6))
triples = list(combinations(indices, 3))
for q in range(3):
    solutions = []
    for choice in combinations(triples, q):
        if q == 2 and set(choice[0]) | set(choice[1]) != indices:
            continue
        for t in product(range(2), repeat=6):
            if sum(t) > q or sum(t) % 2 != 1:
                continue
            if any((t[0] + sum(t[i] for i in j)) % 2 for j in choice):
                continue
            solutions.append((choice, t))
            assert q == 1 and t[0] == 0
            p = t.index(1)
            assert p not in choice[0]
            assert all((t[0] + sum(t[i] for i in j)) % 2 == 1
                       for j in triples if len(set(j) & set(choice[0])) == 1)
    assert len(solutions) == [0, 20, 0][q]
print('five pairs: 20 labelled choices, all with one independent exterior conic')
