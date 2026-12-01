"""Enumerate branch tangent cycles consistent with three saturated direction orders."""
from itertools import combinations_with_replacement, product

total = (1, 1, 2)
cycles = [v for v in product(range(2), range(2), range(3)) if any(v)]
compatible = [v for v in cycles if sum(x > 0 for x in v) != 2]
partitions = []
for size in range(1, 5):
    for parts in combinations_with_replacement(compatible, size):
        if tuple(map(sum, zip(*parts))) == total:
            partitions.append(parts)
assert set(partitions) == {
    ((0, 0, 1), (0, 0, 1), (0, 1, 0), (1, 0, 0)),
    ((0, 0, 2), (0, 1, 0), (1, 0, 0)),
    ((0, 0, 1), (1, 1, 1)),
    ((1, 1, 2),),
}
for parts in partitions:
    lengths = []
    for cycle in parts:
        e = sum(cycle)
        generic_ranks = [e - order for order in cycle]
        length = max(generic_ranks)
        assert length == e - int(all(cycle))
        lengths.append(length)
    assert sum(lengths) == (3 if any(all(v) for v in parts) else 4)
print("Verified four tangent-cycle allocations and all local fibre lengths.")
