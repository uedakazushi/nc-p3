"""Check all degree-three multiplicity budgets for an axis avoiding the conic."""

from itertools import product


def candidates():
    for first, terminal, outside, line_hit in product(range(4), repeat=4):
        if terminal > first:
            continue
        if first + terminal + 3 * outside + 2 * line_hit != 3:
            continue
        if outside == 0 and (terminal != 0 or first > 2):
            continue
        adjoint_degree = first + terminal + 2 * outside + line_hit
        yield first, terminal, outside, line_hit, adjoint_degree


assert set(candidates()) == {(0, 0, 1, 0, 2), (1, 0, 0, 1, 2)}

# Once the conic value is the vertex, each axis must contain one distinct
# nonvertex value from the relevant pair. The remaining exterior marks are roots.
first_axis, second_axis, elsewhere = range(3)
possible = {
    pair for pair in product(range(3), repeat=2)
    if first_axis in pair and second_axis in pair
}
assert possible == {(first_axis, second_axis), (second_axis, first_axis)}
assert [root_count for root_count in (2, 3, 4) if root_count >= 4] == [4]
print("Checked both reduced multiplicity budgets and both vertex-axis assignments.")

allocations = [(first, second) for first, second in product(range(1, 4), repeat=2)
               if first + second == 3]
assert allocations == [(1, 2), (2, 1)]
# A residual line using exactly one centre can only use A alone or a singleton.
centres = set()
for a, near, s, t in product(range(2), repeat=4):
    if near <= a and 0 < 2 - a - near - s - t <= 1:
        centres.add((a, near, s, t))
assert centres == {(1, 0, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)}
print("Checked the two terminal multiplicities and all degree-one residual-line profiles.")
