"""Check the adjoint-conic lattice and the genus-two ruling alternatives."""
from itertools import combinations_with_replacement
from fractions import Fraction

assert [k for k in range(1, 6) if Fraction(1, 2) <= Fraction(2, k) <= Fraction(5, 4)] == [2, 3, 4]
assert 5*Fraction(1, 2) - 4 + 7*Fraction(1, 2) == 2
assert (7 + 2*7) % 2 == 1
for k in (2, 3):
    possibilities = []
    for cluster in combinations_with_replacement(range(k+1), 7):
        mixed = 7 + sum(cluster)
        input_square = k*mixed - 3*k*k
        extra = input_square - sum(m*m for m in cluster) - 8
        if extra >= 0 and (k != 2 or mixed % 2 == 0):
            possibilities.append((cluster, extra))
    if k == 2:
        assert possibilities == [((1,)*7, 1)]
    else:
        assert possibilities == [((1,)*(7-j)+(2,)*j, 0) for j in range(8)]
assert [e for e in range(8) if (5+3*e) % 2 == 0 and 5-3*e >= 0] == [1]
assert 3*(-1)+4 == 1 and 2*(-1)+4 == 2
assert 2*(4-3) == 2
print("PASS: seven kernel centers, input multiplicities, parity, negative section and conductor degree")
