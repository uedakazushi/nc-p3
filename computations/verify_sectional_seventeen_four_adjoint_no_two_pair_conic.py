"""Enumerate the six labelled contraction sources, allowing coincident values."""
from itertools import product

# A mark on the plane is at the vertex, on just one axis, or off both axes.
exterior, vertex, first, second, neither = range(5)
allowed = {(first, vertex), (second, vertex)}
solutions = set()
for labels in product(range(5), repeat=6):
    root1, root2, prior_a, prior_b, secant, conic = labels
    if labels.count(exterior) < 4:
        continue
    if conic == vertex and vertex in (prior_a, prior_b):
        continue
    for axis in allowed:
        if not any(x in axis for x in (prior_a, prior_b)):
            break
        if conic not in axis and not any(x in axis for x in (root1, root2)):
            break
    else:
        solutions.add(labels)
assert len(solutions) == 4
for labels in solutions:
    assert labels[:2].count(vertex) == labels[2:4].count(vertex) == 1
    assert labels[4:] == (exterior, exterior)
assert all(1 + 6*b != 3 for b in range(4))
assert [a for a in range(4) if 2*a + 3 == 3] == [0]
print("All six-source placements and both common-vertex multiplicity equations verified.")
pairs = [(a, b) for a, b in product(range(2), repeat=2) if a + b <= 1]
assert not any((2+a) % 2 == (2+b) % 2 == 1 for a, b in pairs)
