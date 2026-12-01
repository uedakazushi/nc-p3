"""Check the multiplicity profiles and the small old-degree budgets."""

from itertools import product


profiles = {
    (2 + a, 2 + b)
    for a, b in product(range(2), repeat=2)
    if a + b <= 1
}
assert profiles == {(2, 2), (2, 3), (3, 2)}
assert all(min(profile) == 2 for profile in profiles)

# A reduced degree-two axis divisor uses B alone. Its two possible line
# components have input degrees one and two. Root terms are nonnegative.
line_budgets = {
    (d0_intersection, root_intersection)
    for d0_intersection, root_intersection in product(range(3), repeat=2)
    if 1 == 2 * d0_intersection + 1 + root_intersection
}
assert line_budgets == {(0, 0)}
unused_centre_budgets = {
    (d0_intersection, root_intersection)
    for d0_intersection, root_intersection in product(range(3), repeat=2)
    if 1 == 2 * d0_intersection + root_intersection
}
assert unused_centre_budgets == {(0, 1)}
assert (2 * 1 - 1, 2 * 1) == (1, 2)

# Check both double-plane root intersections that can occur in the coordinate
# pencil of xyz+w²(px+qy+rz+sw), including the special A3 member.
for matrix, coefficients, old_degrees in [
    ([[-2]], [1], [1]),
    ([[-2, 1, 0], [1, -2, 1], [0, 1, -2]], [1, 2, 1], [0, 1, 0]),
]:
    assert all(sum(x*y for x, y in zip(row, coefficients)) + 2 * degree == 0
               for row, degree in zip(matrix, old_degrees))
print("Verified both axis-degree profiles up to order, line budgets, and the A1/A3 coefficient equations.")
