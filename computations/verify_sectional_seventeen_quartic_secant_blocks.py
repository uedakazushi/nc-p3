"""Exhaust the possible component labels of one eight-point plane section."""
from itertools import combinations_with_replacement, combinations
components_checked = 0
for number in range(1,9):
    for degrees in combinations_with_replacement(range(1,9), number):
        if sum(degrees) != 8:
            continue
        labels = [i for i,d in enumerate(degrees) for _ in range(d)]
        for first in combinations(range(8), 4):
            block = set(first)
            choices = {}
            for i,j in combinations(range(8),2):
                key = (labels[i],labels[j])
                choices.setdefault(key,set()).add((i in block) == (j in block))
            if any(len(c)>1 for c in choices.values()):
                continue
            assert number > 1
            contributing = {labels[i] for i in block}
            assert sum(degrees[i] for i in contributing) == 4
            components_checked += 1
assert components_checked > 0
print("PASS: every invariant four-plus-four partition groups whole plane components")
