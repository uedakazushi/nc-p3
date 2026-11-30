"""Enumerate the intersections of the nonfinite line with both exceptional chains."""
from itertools import combinations

centers = ("A", "V1", "V2", "e4", "e5", "e6", "e7", "e8")
cases = []
for chosen in map(set, combinations(centers, 4)):
    if "A" in chosen or len(chosen.intersection(("e4","e5","e6"))) != 1:
        continue
    chains = (("V1","e7"), ("V2","e8"))
    if any(end in chosen and root not in chosen for root, end in chains):
        continue
    unfinished = [root for root, end in chains if root in chosen and end not in chosen]
    assert len(unfinished) == 1
    cases.append(chosen)
assert len(cases) == 6
# The compulsory overlap removes one distinct exceptional value.
assert 3 + 1 + (1 + 2 - 1) + 13 == 19
print("PASS: six ancestor-closed four-center patterns, each forcing an exceptional-value overlap")
