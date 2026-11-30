"""Enumerate the six-center line classes on a reduced residual tangent line."""
from itertools import combinations

kernel = (2, 2, 1, 1, 1, 1)
input_system = (2, 2, 2, 1, 1, 1)
assert 5 - sum(input_system[:2]) == 1
assert 7 - 5 == 2
patterns = set()
for size in range(7):
    for subset in combinations(range(6), size):
        if {0, 1} <= set(subset):
            continue
        if sum(kernel[i] for i in subset) != 4:
            continue
        if sum(input_system[i] for i in subset) != 5:
            continue
        assert 2 in subset
        patterns.add(tuple(sorted(kernel[i] for i in subset)))
assert patterns == {(1, 1, 1, 1), (1, 1, 2)}
print("PASS: tangent coefficient bound and both residual-line center profiles")
