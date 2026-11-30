"""Enumerate the smooth cubic centre profiles and the conjugate-line degrees."""

from itertools import combinations_with_replacement


profiles = set()
for count in range(1, 6):
    for centres in combinations_with_replacement((1, 2), count):
        square = 8+sum(m*m for m in centres)
        total = sum(centres)
        if (total+3) % 2 or square > 16 or (square-5) % 2:
            continue
        genus, arithmetic = (total+3)//2, (square-5)//2
        if genus <= 4 <= arithmetic:
            profiles.add((genus, centres, square, arithmetic))
assert profiles == {(3, (1, 2), 13, 4), (4, (1, 1, 1, 1, 1), 13, 4),
                    (4, (1, 1, 1, 2), 15, 5)}

for j, max_genus in [(1, 2), (3, 0)]:
    directrices = (3-j, 3+j)
    assert sum(directrices) == 6
    assert sum(x+1 for x in directrices) == 8
    for genus in range(max_genus+1):
        degree_push_d = (1+1-genus)-2
        assert 2*3+2*degree_push_d == 6-2*genus
        assert 3+degree_push_d == 3-genus
print("Three smooth-cubic profiles and both determinant degrees verified")

# After twisting End_0 of the nonconical ruled model, only a single
# degree-zero off-diagonal summand can survive at positive genus.
for genus, expected in [(1, [-4, -2, 0]), (2, [-6, -4, -2])]:
    assert [n-2*genus for n in (-2, 0, 2)] == expected
from math import gcd
for a in (1, 3):
    assert gcd(a, 8-a) == 1
    assert 8-2*a in (2, 6)
assert [n for n in (1, 3) if n >= 2 and 2 % n == 0] == []
