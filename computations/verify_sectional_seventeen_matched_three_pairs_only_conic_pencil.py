"""Verify the plane and exceptional classes in the free-cubic exclusion."""
from itertools import product

# Entries after the plane degree are multiplicities in the total transform basis.
# The last four pairs are the two L positions followed by the three exterior flags.
F = (3, 2, 1, 1, 1, 1, 1, 0, 0)
L = (1, 1, 1, 0, 0, 0, 0, 0, 0)
H = (4,) + (1,) * 8


def intersection(left, right):
    return left[0] * right[0] - sum(x * y for x, y in zip(left[1:], right[1:]))


def pencil_intersection(degree, through_a, through_b, pairs):
    weights = (through_a, through_b) + tuple(v for flag in pairs for v in (flag, flag))
    return intersection(F, (degree,) + weights)


residual = tuple(x - y for x, y in zip(F, L))
assert residual == (2, 1, 0, 1, 1, 1, 1, 0, 0)
assert intersection(F, F) == intersection(F, L) == intersection(F, residual) == 0
assert (intersection(H, L), intersection(H, residual)) == (2, 3)

# Assign U and V to the two hypothetical lines, and put A on at least one.
for u_line, v_line, a_line in product(range(2), repeat=3):
    intersections = [
        pencil_intersection(1, i == a_line, False, (i == u_line, i == v_line, False))
        for i in range(2)
    ]
    assert min(intersections) < 0

assert pencil_intersection(2, True, True, (True, True, False)) == -1
print("Verified all eight line assignments and the irreducible five-centre class.")
