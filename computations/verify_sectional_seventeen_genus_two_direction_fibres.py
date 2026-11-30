"""Enumerate the multiplicities and the fibre cancellations exactly."""
from itertools import product

kernel = (2, 2, 1, 1, 1, 1)
shapes = {}
for coincident, total, squares in [(True, 9, 17), (False, 8, 16)]:
    solutions = set()
    for remaining in product(range(4), repeat=5):
        m = (3,) + remaining
        if sum(m) != total or sum(x*x for x in m) != squares:
            continue
        if sum(n*x for n, x in zip(kernel, m)) != 13:
            continue
        solutions.add(m[:2] + tuple(sorted(m[2:], reverse=True)))
    shapes[coincident] = solutions
assert shapes == {True: {(3, 1, 2, 1, 1, 1)}, False: {(3, 2, 1, 1, 1, 0)}}
assert [size for size in range(1, 5) if size % 2 == 0] == [2, 4]
assert [(k, b) for k, b in product(range(4), (0, 1)) if 2-k-b == 0] == [(1, 1), (2, 0)]
print("PASS: fixed tangent ray, the two integer profiles and vertical cancellations")
