"""Exact Picard-lattice enumeration for a rank-one line on the genus-three model."""

from itertools import combinations_with_replacement
from math import gcd

expected = {
    (2, (0,)*5+(1,)*3): (1, 0),
    (3, (0,)+(1,)*7): (2, 1),
    (3, (0,)*2+(1,)*5+(2,)): (0, 0),
}
found = {}
for degree in range(5):
    for multiplicities in combinations_with_replacement(range(degree+1), 8):
        input_degree = 4*degree-sum(multiplicities)
        square = degree**2-sum(m*m for m in multiplicities)
        if input_degree != 5 or square < 0:
            continue
        canonical_degree = degree-input_degree
        assert (square+canonical_degree) % 2 == 0
        genus = 1+(square+canonical_degree)//2
        assert gcd(input_degree, degree) == 1
        assert square < 4
        found[degree, multiplicities] = square, genus
assert found == expected

for degree, n_centres in [(1, 1), (2, 5)]:
    assert 4*degree-n_centres == 3
    possible_old = [old for old in range(6)
                    if 0 <= n_centres-old <= 3 and 3*degree-old >= 3]
    assert possible_old == ([0] if degree == 1 else [2, 3])
print("PASS: three movable pencils, base point counts, residual genera and triple-cover centre bounds")
