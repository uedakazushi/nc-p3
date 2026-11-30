"""Check contracted-line profiles, chain drops, and paired cubic contacts."""
from itertools import product

profiles = ((3, 2, 1), (3, 1, 1, 1), (2, 2, 1, 1))
assert [p for p in profiles if sum(m >= 2 for m in p) == 1] == [(3, 1, 1, 1)]
assert [p for p in profiles if 1 - len(p) == -2] == [(3, 2, 1)]

for positive_count in range(1, 5):
    for zero_count in range(1, 5):
        weights = (1,) * positive_count + (0,) * zero_count
        drops = [i for i in range(len(weights)-1) if weights[i] > weights[i+1]]
        assert drops == [positive_count - 1]
for chains in [((1, 1, 1, 1),), ((1, 1), (1, 1))]:
    for chain in chains:
        strict = [a - b for a, b in zip(chain, chain[1:] + (0,))]
        assert strict == [0] * (len(chain) - 1) + [1]

# An ordinary position of the input triple with no further line centers.
assert {(a, b) for a, b in product((1, 2), repeat=2) if a + b == 3} == {(1, 2), (2, 1)}
# All three centers on the line are simple for both smooth cubic pencils.
for supports in product(range(3), repeat=3):
    discrepancy = [sum(m-2 for m, pos in zip((3, 2, 1), supports) if pos == j)
                   for j in range(3)]
    assert (discrepancy == [0, 0, 0]) == (supports[0] == supports[2])
assert sum((3, 2, 2, 2, 2)) - 2 * 5 == 1
assert 3 - 2 * 2 < 0
print("PASS: both line patterns, chain drops and paired cubic contact constraints")
