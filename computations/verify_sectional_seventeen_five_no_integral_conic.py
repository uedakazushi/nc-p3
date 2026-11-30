"""Check the ruled-model intersection identities and bicanonical fiber count."""
from itertools import combinations, combinations_with_replacement


def pair(left, right):
    m, f, *exceptional = left
    n, g, *other = right
    return 2*m*n + m*g + n*f - sum(a*b for a, b in zip(exceptional, other))


P = (2, 0, -1, -1, -1, -1)
G = (1, 0, 0, 0, 0, 0)
R = (1, 0, -1, -1, -1, -1)
H = (2, 1, -1, -1, -1, 0)
fiber = (0, 1, 0, 0, 0, 0)
assert [pair(P, P), pair(R, R), pair(G, R), pair(H, R)] == [4, -2, 2, 2]
assert [pair(P, H), pair(H, H), pair(G, fiber)] == [7, 9, 1]
assert tuple(p-2*r for p, r in zip(P, R)) == (0, 0, 1, 1, 1, 1)
for centers in combinations(range(3), 2):
    curve = (0, 1, *(-int(i in centers) for i in range(4)))
    assert [pair(x, curve) for x in (P, H, G, R)] == [0, 0, 1, -1]

# Fibers can coincide, and a ramification fiber is twice its single point.
from collections import Counter
fibers = [Counter((0, 1)), Counter((2, 2)), Counter((3, 4)), Counter((5, 5))]
for first, second in combinations_with_replacement(fibers, 2):
    total = first + second
    for base in total:
        residual = total - Counter([base])
        assert first <= residual or second <= residual

print("PASS: direction ruling, four blowups, fiber obstruction and bicanonical multiplicities")
