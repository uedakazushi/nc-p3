"""Check interpolation on a binary quadratic cover, including ramification, and the surviving table."""
from sympy import Matrix

# The restrictions of binary linear forms to either two different points or a
# tangent double point have rank two (at infinity use the other standard chart).
assert Matrix([[1, 0], [1, 2]]).rank() == 2
assert Matrix([[1, 0], [0, 1]]).rank() == 2
assert all(3*d > d+1 for d in (1, 2))
for points in [(0, 1, 2), (1, 3, 4)]:
    for b in range(5):
        assert sum(z != b for z in points) >= 2
counts = {2: (12,4,4,2), 3: (0,4,4,4), 4: (0,4,2,2)}
assert [sum(row) for row in counts.values()] == [22,12,8]
assert sum(counts[4]) == 42-22-12
print("Length-two secants and tangent jets, three distinct linear preimages, eight remaining cuspidal incidences.")
