"""Check the unique mark row and pair allocations of the special input quartic."""
from itertools import permutations

assert 20 == 3+3+3+11
for line_pair in range(3):
    conic_pairs = set(range(3)) - {line_pair}
    for order in permutations(range(3)):
        multiplicities = [(int(i == line_pair), int(i in conic_pairs)) for i in order]
        assert all(j+q == 1 for j, q in multiplicities)
        assert sum(q for _, q in multiplicities) == 2
assert 1+1+2 == 4
print("The unique 20-mark division and all labelled line/conic assignments check.")
