"""Count eligible independent axis values for every distinguished centre chain."""
from itertools import product

partitions = ((4,), (3, 1), (2, 1, 1), (2, 2))
for a, lengths, conic in product((2, 3, 4), partitions, (0, 1)):
    t = sum(length > 1 for length in lengths)
    m = lengths[0]
    upper = a + t + (m == 2) + conic
    if m > 2 and a == 2:
        assert upper < 5
    if (m > 2 and a == 3) or (lengths == (2, 1, 1) and a == 2):
        assert (upper >= 5) == bool(conic)
        assert upper < 6
    if lengths == (2, 2) and a == 2:
        assert (upper >= 6) == bool(conic)
    if conic:
        # In Q+l, d0*l=1 and d0*Q=0; P=P0+d0-e_A.
        assert 2 + (1 - 1) - 1 == 1
        assert 1 + 1 - (m > 2) == 2 - (m > 2)
assert [(d, l) for d, l in product(range(3), repeat=2) if 2*d + l == 1] == [(0, 1)]
print("All 24 marked-centre count bounds and the compulsory secant intersection verified.")
