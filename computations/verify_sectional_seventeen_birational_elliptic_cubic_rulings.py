"""Numerical checks for the elliptic cubic ruling proof and its integral vertical cycles."""

from itertools import combinations_with_replacement

from verify_sectional_seventeen_no_elliptic_kernel_cone import triple_degree


assert 3+2*4-3 == 8
allowed = [a for a in range(2, 9) if 8-a >= a+2]
assert allowed == [2, 3]
assert [8-2*a-2 for a in allowed] == [2, 0]
assert [3+triple_degree(b, 1)+(2*b-3)//3 for b in (3, 4, 5)] == [7, 12, 18]

# Give the double centre fibre label 0, with at most four other supporting fibres.
partitions = set()
for sites in combinations_with_replacement(range(5), 4):
    singles = [sites.count(i) for i in range(5)]
    costs = [n+6*int(i == 0) for i, n in enumerate(singles)]
    if all(cost % 2 == 0 for cost in costs):
        assert sum(cost//2 for cost in costs) == 5
        partitions.add(tuple(sorted(n for n in singles if n)))
assert 3 + 4//2 - 2 == 3  # Degree of the flex divisor after cancelling 2*t_b.
assert -(6+2)//2+3 == -1  # First exceptional over a double centre with two successors.
assert -4//2+1 == -1  # First exceptional over a simple site in a four-centre fibre.
assert partitions == {(2, 2), (4,)}
print("Checked the degree-one mark bounds and the two possible simple-centre fibre partitions.")
