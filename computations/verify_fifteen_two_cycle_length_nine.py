"""Exact finite check for the length-nine two-five-cycle obstruction."""

from itertools import combinations, combinations_with_replacement, product

from sympy import Matrix, eye, primitive_root, zeros
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ


PRIME = 101
DIMENSION = 4
L_FORMS = [
    [1, 0, 0, 0],
    [0, 1, -1, 0],
    [0, 0, 0, 1],
    [1, -1, 0, 0],
    [0, 0, 1, -1],
]
ACTIVE_PAIRS = [(0, 3), (1, 3), (1, 4), (2, 4), (0, 2)]
EDGE_PAIRS = [(0, 1), (3, 4), (1, 2), (0, 4), (2, 3)]


def tangent_pairs(vertex):
    return (((vertex + 1) % 5, vertex), ((vertex - 1) % 5, (vertex - 1) % 5))


def exponent_bound():
    """Bound the order of each unknown by the annihilator of its lattice quotient."""
    b, c, d, e, sign = [eye(5).row(i) for i in range(5)]
    factors = [zeros(1, 5), b, c, d, e]
    anchor = [factors[i] + factors[j] for i, j in ACTIVE_PAIRS]
    edge = [factors[i] + factors[j] for i, j in EDGE_PAIRS]
    vertex_scale = [
        sign + sum(((-1) ** (j + 1) * edge[(i + j) % 5] for j in range(5)),
                   zeros(1, 5))
        for i in range(5)
    ]
    t = [a + z for a, z in zip(anchor, vertex_scale)]
    planes = [t[2] - t[3], t[3] - t[4], t[0] - t[4], t[0] - t[1]]
    for size in (2, 3, 4):
        for containing in combinations(range(4), size):
            equations = [2 * sign] + [planes[i] for i in containing]
            for i in range(4):
                if i not in containing:
                    equations.extend(t[j] - anchor[i] + edge[k] for j, k in tangent_pairs(i))
            smith = smith_normal_form(Matrix.vstack(*equations), domain=ZZ)
            assert smith[4, 4] and 20 % abs(smith[4, 4]) == 0


def symmetric_product(u, v):
    pairs = combinations_with_replacement(range(len(u)), 2)
    return [u[i] * v[j] if i == j else u[i] * v[j] + u[j] * v[i] for i, j in pairs]


def columns_to_matrix(columns):
    return list(map(list, zip(*columns)))


def multiply(left, right):
    return [[sum(x * y for x, y in zip(row, column)) % PRIME
             for column in zip(*right)] for row in left]


def symmetric_matrix(matrix):
    columns = columns_to_matrix(matrix)
    return columns_to_matrix(
        symmetric_product(columns[i], columns[j])
        for i, j in combinations_with_replacement(range(len(columns)), 2)
    )


def square_basis():
    vertices = [list(eye(4).col(i)) for i in range(4)] + [[1] * 4]
    columns = [symmetric_product(v, v) for v in vertices]
    columns.extend(symmetric_product(v, vertices[(i + 1) % 5])
                   for i, v in enumerate(vertices))
    basis = Matrix(columns_to_matrix(columns))
    inverse = [
        [int(z.p) * pow(int(z.q), -1, PRIME) % PRIME for z in row]
        for row in basis.inv().tolist()
    ]
    return basis.tolist(), inverse


def defect_has_rank_at_least_two(d, vertex_scale, edge_scale, basis, inverse):
    second_factors = [[factor * x % PRIME for x in row] for factor, row in zip(d, L_FORMS)]
    equation = [sum(s * pow(factor, -1, PRIME) * x for s, factor, x in
                    zip([1, -1, -1, -1, -1], d, column)) % PRIME
                for column in zip(*L_FORMS)]
    pivot = next(i for i, value in enumerate(equation) if value)
    plane_columns = []
    for j in range(DIMENSION):
        if j != pivot:
            column = [int(i == j) for i in range(DIMENSION)]
            column[pivot] = -equation[j] * pow(equation[pivot], -1, PRIME) % PRIME
            plane_columns.append(column)
    diagonal = vertex_scale + edge_scale
    square_map = multiply([[value * scale % PRIME for value, scale in zip(row, diagonal)]
                           for row in basis], inverse)
    first = symmetric_matrix(L_FORMS)
    second = multiply(symmetric_matrix(second_factors), square_map)
    difference = [[(x - y) % PRIME for x, y in zip(right, left)]
                  for right, left in zip(second, first)]
    on_plane = multiply(difference, symmetric_matrix(columns_to_matrix(plane_columns)))
    # A nonzero two-row minor certifies a nonzero minor in characteristic zero.
    first_nonzero = next((row for row in on_plane if any(row)), None)
    if first_nonzero is None:
        return False
    pivot = next(i for i, value in enumerate(first_nonzero) if value)
    return any((first_nonzero[pivot] * value - row[pivot] * first_nonzero[i]) % PRIME
               for row in on_plane for i, value in enumerate(row))


def main():
    exponent_bound()
    basis, inverse = square_basis()
    root = pow(int(primitive_root(PRIME)), (PRIME - 1) // 20, PRIME)
    roots = [pow(root, i, PRIME) for i in range(20)]
    assert len(set(roots)) == 20
    checked = 0
    for tail in product(roots, repeat=4):
        d = (1,) + tail
        if any(d[i] == d[j] for i, j in ACTIVE_PAIRS):
            continue
        anchor = [d[i] * d[j] % PRIME for i, j in ACTIVE_PAIRS]
        edge_scale = [pow(d[i] * d[j] % PRIME, -1, PRIME) for i, j in EDGE_PAIRS]
        for sign in (1, PRIME - 1):
            vertex_scale = []
            for i in range(5):
                value = sign
                for offset in range(5):
                    value = value * pow(edge_scale[(i + offset) % 5], (-1) ** offset, PRIME) % PRIME
                vertex_scale.append(value)
            t = [x * y % PRIME for x, y in zip(anchor, vertex_scale)]
            containing = (t[2] == t[3], t[3] == t[4], t[0] == t[4], t[0] == t[1])
            if sum(containing) < 2:
                continue
            if any(t[j] != anchor[i] * edge_scale[k] % PRIME
                   for i in range(4) if not containing[i] for j, k in tangent_pairs(i)):
                continue
            checked += 1
            assert defect_has_rank_at_least_two(d, vertex_scale, edge_scale, basis, inverse)
    assert checked == 14
    print(f"All {checked} residual length-nine scale candidates excluded.")


if __name__ == "__main__":
    main()
