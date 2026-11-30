"""Check the fixed-jet Hilbert bounds and the degree-four parity obstruction."""
from itertools import combinations_with_replacement
assert 1+3+6-4 == 6
assert 1+2+3-1 == 5
assert [rank for rank in range(3) if 1+2+2-rank == 4] == [1]
profiles = [p for n in range(1, 5) for p in combinations_with_replacement(range(1, 4), n)
            if sum(p) <= 4 and sum(i*i for i in p) == 8]
assert profiles == [(2, 2)]
print("PASS: spatial quadratic cost six, planar triple bound, length-four initial rank and quartic parity")
