"""Enumerate all k=2, x=3 chains and full-chain four-point line supports."""
from itertools import combinations

profiles = [
    ([2, 1, 1, 2, 2], [1, 1, 1, 0, 0]),
    ([2, 2, 2, 2], [1, 2, 0, 0]),
    ([3, 1, 2, 2], [2, 1, 0, 0]),
    ([4, 2, 2], [3, 0, 0]),
]
for lengths, marked in profiles:
    chains, on_line = [], set()
    start = 0
    for length, passes in zip(lengths, marked):
        chain = tuple(range(start, start + length))
        chains.append(chain)
        on_line.update(chain[:passes])
        start += length
    assert start == 8 and len(on_line) == 3
    choices = []
    for size in range(len(chains) + 1):
        for subset in combinations(chains, size):
            points = set().union(*subset)
            if len(points) == 4 and len(on_line & points) <= 1:
                choices.append(points)
    assert all(len(a & b) != 1 for a, b in combinations(choices, 2))
print("No two distinct contracted four-centre lines can realize the required marks.")
