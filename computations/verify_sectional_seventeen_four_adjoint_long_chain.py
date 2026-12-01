"""Check the resolution cycles and the signed centre coefficients for long chains."""
from itertools import product


def intersection_matrix(weights, edges):
    size = len(weights)
    matrix = [[0] * size for _ in weights]
    for i, weight in enumerate(weights):
        matrix[i][i] = -weight
    for i, j in edges:
        matrix[i][j] = matrix[j][i] = 1
    return matrix


def intersections(matrix, cycle):
    return [sum(m * c for m, c in zip(row, cycle)) for row in matrix]


def check_cycle(weights, edges, multiplicity, target):
    matrix = intersection_matrix(weights, edges)
    cycle = [1] * len(weights)
    while any(x > 0 for x in intersections(matrix, cycle)):
        positive = next(i for i, x in enumerate(intersections(matrix, cycle)) if x > 0)
        cycle[positive] += 1
    assert cycle == target
    square = sum(c * x for c, x in zip(cycle, intersections(matrix, cycle)))
    canonical_degree = sum(c * (weight - 2) for c, weight in zip(cycle, weights))
    assert square == -multiplicity and square + canonical_degree == -2
    return matrix


matrix = check_cycle([2, 2, 2, 3], [(0, 1), (1, 2), (1, 3)], 3, [1, 2, 1, 1])
assert intersections(matrix, [1, 0, 1, 0]) == [-2, 2, -2, 0]
check_cycle([3, 2, 2], [(0, 1), (1, 2)], 3, [1, 1, 1])
check_cycle([3, 2, 2, 3], [(0, 1), (1, 2), (2, 3)], 4, [1, 1, 1, 1])

# n=3 gives 3a+b=3 and a,b<=1, whence a>=1. For n=1, b<=1 gives a>=0.
for degree, floor, expected in [(3, 1, [(1, 0)]), (1, 0, [(0, -1), (1, -4)])]:
    pairs = [(a, 2 * degree - 3 - 3*a) for a in range(floor, 2)]
    assert pairs == expected
# n=1, the horizontal part can only contain the two terminal exceptionals.
solutions = []
for x, y in product(range(4), repeat=2):
    if x + y != 3:
        continue
    a, b = 0, -1  # c1>=1 forces a<=0, hence this unique pair.
    c1 = 1-a
    c2 = c1-a
    if (1-x, c2-y) == (b, a):
        solutions.append((x, y))
assert solutions == [(2, 1)]
print('Verified three fundamental cycles, the even intersection row, and the terminal coefficients.')
