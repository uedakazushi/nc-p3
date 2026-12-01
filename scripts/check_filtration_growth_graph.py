#!/usr/bin/env python3
"""Exact checks for filtration_growth_graph.tex and point_serre_test.tex.

2026-12-02 / v2. Requires SymPy. No floating-point calculations.
These finite checks verify the stated matrices and examples. The notes prove
the walk-growth theorem, cohomology vanishing, actual filtrations, and point
Serre assertions; the point rank targets alone do not prove exactness.
"""

from functools import lru_cache
from itertools import product
from math import comb

import sympy as sp


C = sp.Matrix([[1, 4, 10, 20], [0, 1, 4, 10], [0, 0, 1, 4], [0, 0, 0, 1]])
D = sp.Matrix([[1, 3, 3, 1], [0, 1, 2, 1], [0, 0, 1, 1], [0, 0, 0, 1]])
L = sp.zeros(4)
for row in range(1, 4):
    L[row, row - 1] = 1
P = -C * C.inv().T
Q = (sp.eye(4) + L) ** 4
v_B = C * sp.ones(4, 1)
b_standard = sp.Matrix([4, 6, 4, 1])

assert P * D == D * Q
assert D * b_standard == v_B
assert (P - sp.eye(4)) ** 4 == sp.zeros(4)
assert (P - sp.eye(4)) ** 3 * v_B == 256 * sp.ones(4, 1)
assert sp.Matrix.hstack(*(P**r * v_B for r in range(4))).rank() == 4

iteration = sp.symbols("m", integer=True, nonnegative=True)
Q_iteration = sum(
    (sp.expand_func(sp.binomial(4 * iteration, r)) * L**r for r in range(4)),
    sp.zeros(4),
)
P_iteration = D * Q_iteration * D.inv()


def graph_data(matrix):
    """SCCs and cycle heights, with column j representing edges out of j."""
    size = matrix.rows
    outgoing = [{i for i in range(size) if matrix[i, j]} for j in range(size)]
    assert all(outgoing), "A nonzero generator cannot have a zero column."
    reachable = []
    for start in range(size):
        seen, pending = {start}, [start]
        while pending:
            for target in outgoing[pending.pop()]:
                if target not in seen:
                    seen.add(target)
                    pending.append(target)
        reachable.append(seen)
    remaining = set(range(size))
    components = []
    while remaining:
        start = min(remaining)
        component = {j for j in remaining if j in reachable[start] and start in reachable[j]}
        components.append(component)
        remaining -= component
    owner = {vertex: index for index, component in enumerate(components) for vertex in component}
    cyclic = [len(component) > 1 or bool(matrix[min(component), min(component)]) for component in components]
    for component, is_cyclic in zip(components, cyclic):
        if is_cyclic:
            assert all(sum(matrix[i, j] for i in component) == 1 for j in component)
    arrows = [set() for _ in components]
    for source in range(size):
        arrows[owner[source]].update(owner[target] for target in outgoing[source] if owner[target] != owner[source])

    @lru_cache(None)
    def height(index):
        return int(cyclic[index]) + max((height(target) for target in arrows[index]), default=0)

    heights = [height(owner[j]) for j in range(size)]
    lengths = sorted(len(component) for component, flag in zip(components, cyclic) if flag)
    transient_count = sum(not flag for flag in cyclic)
    return heights, lengths, transient_count


def check_example(name, matrix, dimensions, b, expected_heights, expected_lengths):
    assert matrix.rows == matrix.cols == dimensions.cols == b.rows
    assert all(value.is_Integer and value >= 0 for value in matrix)
    assert all(value.is_Integer and value >= 0 for value in dimensions)
    assert all(sum(dimensions[:, j]) > 0 for j in range(dimensions.cols))
    assert all(value.is_Integer and value >= 0 for value in b)
    assert dimensions * matrix == P * dimensions
    assert dimensions * b == v_B
    assert dimensions.rank() == 4
    heights, lengths, transient_count = graph_data(matrix)
    assert heights == expected_heights
    assert lengths == expected_lengths
    assert max(heights[j] for j in range(len(heights)) if b[j]) == 4
    for j, height in enumerate(heights):
        dimension_polynomial = sp.expand(sum(P_iteration * dimensions[:, j]))
        assert sp.Poly(dimension_polynomial, iteration).degree() == height - 1
    spectral_variable = sp.symbols("lambda")
    expected_characteristic = spectral_variable**transient_count * sp.prod(
        spectral_variable**length - 1 for length in lengths
    )
    assert sp.expand(matrix.charpoly(spectral_variable).as_expr() - expected_characteristic) == 0
    print(f"PASS {name}: cycle lengths {lengths}, heights {heights}, transient vertices {transient_count}")


check_example("standard four modules", Q, D, b_standard, [4, 3, 2, 1], [1, 1, 1, 1])

# The four types are B, G_1, N and the moving elliptic point family.
# This verifies the numerical transition, not a periodicity of point objects.
elliptic_A = sp.Matrix([
    [1, 0, 0, 0], [1, 1, 0, 0], [0, 16, 1, 0], [0, 224, 16, 1],
])
elliptic_M = sp.Matrix([
    [35, 260, 16, 1], [15, 180, 12, 1], [5, 116, 8, 1], [1, 68, 4, 1],
])
elliptic_b = sp.Matrix([1, 0, 0, 0])
check_example("four moving elliptic types", elliptic_A, elliptic_M, elliptic_b,
              [4, 3, 2, 1], [1, 1, 1, 1])
elliptic_U = D.inv() * elliptic_M
assert list(elliptic_U.diagonal()) == [4, 16, 4, 1]
assert elliptic_M.inv() * P * elliptic_M == elliptic_A
assert elliptic_b[0] * sp.prod(elliptic_A[j + 1, j] for j in range(3)) * elliptic_U[3, 3] == 256
for j in range(3):
    assert elliptic_A[j + 1, j] * elliptic_U[j + 1, j + 1] == 4 * elliptic_U[j, j]

# The geometric example uses the complete intersections (x_0^4,...,x_{r-1}^4).
sharp_A = sp.eye(4) + L
sharp_M = sp.Matrix.hstack(*((P - sp.eye(4)) ** r * v_B for r in range(4)))
sharp_U = D.inv() * sharp_M
check_example("sharp terminal multiplicity 256", sharp_A, sharp_M, sp.eye(4)[:, 0], [4, 3, 2, 1], [1, 1, 1, 1])
assert list(sharp_U.diagonal()) == [4, 16, 64, 256]
for j in range(3):
    assert sharp_A[j + 1, j] * sharp_U[j + 1, j + 1] == 4 * sharp_U[j, j]


def quartic_quotient_dimension(codimension, degree):
    """Count monomials with the first codimension exponents at most three."""
    if degree < 0:
        return 0
    total = 0
    for bounded_exponents in product(range(4), repeat=codimension):
        residual = degree - sum(bounded_exponents)
        if residual >= 0:
            total += comb(residual + 3 - codimension, 3 - codimension)
    return total


geometric_M = sp.Matrix(
    4, 4,
    lambda vertex, codimension: sum(
        quartic_quotient_dimension(codimension, 4 * codimension + j - vertex)
        for j in range(4)
    ),
)
assert geometric_M == sharp_M
assert sharp_M[:, 3] == 256 * sp.ones(4, 1)
print("PASS quartic monomial counts agree with all sixteen geometric dimensions")

# The two normal flags from normal_flag_filtration.tex share the degree-1 class.
periodic_A = sp.Matrix([
    [1, 0, 0, 0, 0], [4, 1, 0, 0, 0], [6, 4, 0, 1, 0],
    [0, 0, 1, 0, 0], [4, 6, 4, 4, 1],
])
periodic_M = sp.Matrix.hstack(D[:, 0], D[:, 1], D[:, 2], D[:, 2], D[:, 3])
check_example("two-cycle example", periodic_A, periodic_M, sp.Matrix([4, 6, 4, 0, 1]), [4, 3, 2, 2, 1], [1, 1, 1, 2])

# Add G=N_0 direct-sum N_0, and filter F(G) using only the original four modules.
transient_A = sp.zeros(5)
transient_A[:4, :4] = Q
transient_A[:4, 4] = 2 * Q[:, 0]
transient_M = sp.Matrix.hstack(D, 2 * D[:, 0])
check_example("transient added generator", transient_A, transient_M, sp.Matrix([4, 6, 4, 1, 0]), [4, 3, 2, 1, 4], [1, 1, 1, 1])

# The point note orders arrows as 0 -> 1 -> 2 -> 3, reversing our vertices.
reversal = sp.zeros(4)
for row in range(4):
    reversal[row, 3 - row] = 1
point_P = reversal * P * reversal
assert point_P == sp.Matrix([
    [-1, 4, -6, 4], [-4, 15, -20, 10],
    [-10, 36, -45, 20], [-20, 70, -84, 35],
])
assert point_P * sp.ones(4, 1) == sp.ones(4, 1)
prefix_images = [point_P * sp.Matrix([int(j < cut) for j in range(4)]) for cut in (1, 2, 3)]
assert prefix_images == [
    sp.Matrix([-1, -4, -10, -20]), sp.Matrix([3, 11, 26, 50]),
    sp.Matrix([-3, -9, -19, -34]),
]
negative_parts = [prefix_images[0], sp.ones(4, 1) - prefix_images[1], prefix_images[2]]
assert negative_parts[1] == sp.Matrix([-2, -10, -25, -49])
assert all(value < 0 for vector in negative_parts for value in vector)

# Given dim K_{a,p}=binomial(4,p), sum the path contributions at each vertex.
point_dimensions = sp.Matrix(
    4, 4,
    lambda vertex, degree: comb(4, degree) * sum(
        comb(vertex - source + 3, 3)
        for source in range(min(vertex, 3 - degree) + 1)
    ),
)
assert point_dimensions == sp.Matrix([
    [1, 4, 6, 4], [5, 20, 30, 16],
    [15, 60, 84, 40], [35, 136, 180, 80],
])
point_ranks = sp.zeros(4, 3)
for vertex in range(4):
    for differential in range(3):
        previous = point_ranks[vertex, differential - 1] if differential else 0
        point_ranks[vertex, differential] = point_dimensions[vertex, differential] - previous
    assert sum((-1)**degree * point_dimensions[vertex, degree] for degree in range(4)) == -1
    assert point_dimensions[vertex, 3] - point_ranks[vertex, 2] == 1
assert point_ranks == sp.Matrix([
    [1, 3, 3], [5, 15, 15], [15, 45, 39], [35, 101, 79],
])
print("PASS point Serre orientation, zero-edge obstruction, complex dimensions and required ranks")

print("All exact matrix, graph, monomial-count, and point-dimension checks passed.")
