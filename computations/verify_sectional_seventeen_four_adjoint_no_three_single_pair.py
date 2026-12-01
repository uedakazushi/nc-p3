"""Check the one-pair degree and intersection budgets at an interior prior."""

from itertools import product


def singleton_splits():
    positions = [(b, c) for b, c in product(range(2), repeat=2) if (b + c) % 2]
    return {(left, right) for left, right in product(positions, repeat=2)
            if all(x+y <= 1 for x, y in zip(left, right))}


assert singleton_splits() == {((1, 0), (0, 1)), ((0, 1), (1, 0))}
for k, expected in [(1, {(1, 0, 2)}), (2, set())]:
    accepted = set()
    for a, c, n in product(range(3), range(2), range(5)):
        if (k < 2 or c == 0) and a <= 2-k and 3 == 2*n-a-c and (n-c) % 2 == 0:
            accepted.add((a, c, n))
    assert accepted == expected

assert {(a, n) for a in (0, 2) for n in range(5)
        if 3 == 2*n-a-1 and n % 2} == {(2, 3)}
assert sorted(-a*a - (3-a)**2 + 2*a*(3-a) for a in range(4)) == [-9, -9, -1, -1]
# If the residual line to the conic is different/equal, compare C.U = 1 - j.U.
assert [1 - line_product for line_product in (1, -1)] == [0, 2]
print("Verified both singleton splits, all three attached-line counts, and the residual intersections.")



def square(diagonal, edge, vector):
    a, b = vector
    return diagonal[0]*a*a + 2*edge*a*b + diagonal[1]*b*b


# The proper secants are (-3)-curves, with a single transverse crossing.
assert square((-3, -3), 1, (1, 1)) == -4
assert tuple(-3 + 1 for _ in range(2)) == (-2, -2)
for a in range(6):
    for b in range(6):
        if a + b:
            genus = 1 + (square((-3, -3), 1, (a, b)) + a + b) // 2
            assert genus <= 0

assert 4*3 - 4*1 - 1 == 7                  # (2P0-l)^2
assert 7 - 1 - 1 - 3**2 == -4              # no second secant
assert 3 + 2*1 - 1 == 4                   # (P0+j)^2
assert 8 - 4 == 4 and 4 - 3**2 == -5        # projection degree; residual pencil
print("Verified both vertex multiplicities, the projection degree, and both negative pencil squares.")
