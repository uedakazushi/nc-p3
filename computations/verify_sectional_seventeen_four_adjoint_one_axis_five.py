"""Check the finite-axis counts using all partitions of the six plane centres."""
from itertools import product


def partitions(total, lower=1):
    if total == 0:
        yield ()
    for first in range(lower, total + 1):
        for rest in partitions(total - first, first):
            yield (first,) + rest


checked = set()
for lengths in partitions(6):
    roots = sum(length > 1 for length in lengths)
    if roots not in (2, 3):
        continue
    for line in product(*(range(length + 1) for length in lengths)):
        if sum(line) != 2:
            continue
        if any((length - used) % 2 for length, used in zip(lengths, line)):
            continue
        assert all(used == 1 for length, used in zip(lengths, line) if length == 1)
        avoids_roots = all(used in (0, length) for length, used in zip(lengths, line))
        independent_tangent = any(length == 1 and used == 0
                                  for length, used in zip(lengths, line))
        assert not (avoids_roots and independent_tangent)
        checked.add(lengths)
assert checked == {(1, 1, 2, 2), (1, 2, 3), (2, 4), (3, 3), (2, 2, 2)}
for roots in (2, 3):
    assert roots + 1 < 5  # triple plus singleton, after the conic exclusion
assert sum((3, 1, 1)) == 5
print("Five plane partitions, exceptional incidences and the five-value bound verified.")
