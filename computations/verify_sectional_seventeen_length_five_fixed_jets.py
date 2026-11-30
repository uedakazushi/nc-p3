"""Enumerate all plane-system multiplicities at a hypothetical triple point."""
from itertools import combinations_with_replacement

profiles = set()
for count in range(1, 5):
    for values in combinations_with_replacement((1, 2), count):
        if sum(values) <= 4 and sum(m*m for m in values) == 8:
            profiles.add(values)
assert profiles == {(2, 2)}
assert all((7-m) % 4 for m in (0, 1, 2))
assert not any(14*n-4*n*n == 8 for n in range(1, 5))
print("Triple-center plane profiles, parity and cone projection degrees verified.")
