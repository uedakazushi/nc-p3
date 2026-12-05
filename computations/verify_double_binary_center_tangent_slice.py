"""Polarize the center and adjacent obstructions on the four-coordinate slice."""

from itertools import combinations, product

from flint import nmod_mat
import numpy as np

from verify_binary_component_crossing import PRIME as P, reduced, sample, tangent_data
from verify_double_binary_quartic_center_second_order import center
from verify_double_binary_transversal import OCTAVIC, marked_directions
from verify_rank_fifteen_opposite_kernels import BOTH, FIRST, PLUS, SECOND, CharacterSystem, schur_source


def main():
    tensor, integral, kernel, inverse = sample(OCTAVIC, 1)
    base = reduced(tensor)
    symmetric, mixed, _ = tangent_data(integral, kernel, inverse)
    systems = {tag: CharacterSystem(kernel, tag) for tag in (PLUS, FIRST, SECOND, BOTH)}
    u, v = map(reduced, marked_directions())

    for tangent in symmetric:
        rows, pivots = center(np.array([base, tangent]))
        assert len(pivots) == 135
        derivative = rows[1, 135:].flatten()
        if derivative.any():
            break
    else:
        raise AssertionError("Missing tangent with nonzero center derivative")

    column = int(np.flatnonzero(derivative)[0])
    scalar_values = {}
    zero = np.zeros_like(base)
    axes = np.eye(4, dtype=np.int64)
    # The four axes, twelve signed pairs and four triples are unisolvent
    # for homogeneous cubics. Axes and positive pairs suffice for quadrics.
    probes = [*axes]
    for i, j in combinations(range(4), 2):
        probes.extend((axes[i] + axes[j], axes[i] - axes[j]))
    probes.extend(sum(axes[list(indices)]) for indices in combinations(range(4), 3))

    quartic_nodes = [exponents for exponents in product(range(5), repeat=4) if sum(exponents) == 4]
    cubic_values = {}
    for point in dict.fromkeys([*(tuple(x) for x in probes), *quartic_nodes]):
        direction = np.array(point, dtype=np.int64)
        x, y, a, b = direction
        first = {PLUS: (x * u + y * v) % P, FIRST: a * mixed[FIRST] % P,
                 SECOND: b * mixed[SECOND] % P}
        source = schur_source(2, [first], inverse)
        second = {tag: systems[tag].solve(value) for tag, value in source.items()}
        layers = [base, sum(first.values()) % P, sum(second.values()) % P]
        rows, pivots = center(np.array(layers))
        assert len(pivots) == 135 and not rows[:2, 135:].any()
        obstruction = rows[2, 135:].flatten()
        scalar = int(obstruction[column]) * pow(int(derivative[column]), -1, P) % P
        assert np.array_equal(obstruction, scalar * derivative % P)
        scalar_values[tuple(direction)] = scalar

        second[PLUS] = (second.get(PLUS, zero) - scalar * tangent) % P
        source = schur_source(3, [first, second], inverse)
        assert all(not systems[tag].obstruction(value).any() for tag, value in source.items())
        third = {tag: systems[tag].solve(value) for tag, value in source.items()}
        layers[2] = sum(second.values()) % P
        layers.append(sum(third.values()) % P)
        rows, pivots = center(np.array(layers))
        assert len(pivots) == 135 and not rows[:3, 135:].any()
        obstruction = rows[3, 135:].flatten()
        scalar = int(obstruction[column]) * pow(int(derivative[column]), -1, P) % P
        assert np.array_equal(obstruction, scalar * derivative % P)
        cubic_values[point] = scalar
        third[PLUS] = (third.get(PLUS, zero) - scalar * tangent) % P
        source = schur_source(4, [first, second, third], inverse)
        assert all(not systems[tag].obstruction(value).any() for tag, value in source.items())


    squared = [scalar_values[tuple(axis)] for axis in axes]
    cross = [
        (scalar_values[tuple(axes[i] + axes[j])] - squared[i] - squared[j]) % P
        for i, j in combinations(range(4), 2)
    ]
    assert squared == [0, 0, 753, 209]
    assert cross == [43, 0, 0, 0, 0, 0]
    def interpolation_matrix(points, degree):
        exponents = [e for e in product(range(degree + 1), repeat=4) if sum(e) == degree]
        return exponents, nmod_mat([
            [int(np.prod([pow(int(x), n, P) for x, n in zip(point, e)], dtype=np.int64) % P)
             for e in exponents]
            for point in points
        ], P)

    exponents, cubic_matrix = interpolation_matrix(probes, 3)
    _, quartic_matrix = interpolation_matrix(quartic_nodes, 4)
    assert quartic_matrix.rank() == 35
    cubic = cubic_matrix.inv() * nmod_mat([[cubic_values[tuple(node)]] for node in probes], P)
    coefficients = [(e, int(c)) for e, c in zip(exponents, cubic.entries()) if c]
    assert coefficients == [
        ((0, 1, 0, 2), 934), ((0, 1, 2, 0), 29),
        ((1, 0, 0, 2), 577), ((1, 0, 2, 0), 655),
        ((1, 2, 0, 0), 352), ((2, 1, 0, 0), 369),
        ((3, 0, 0, 0), 368),
    ]
    print("Cubic center coefficients:", coefficients)
    print("The center correction kills the quartic adjacent obstruction on the slice.")
    print("Quadratic center coefficients in the chosen frame:", squared, cross)
    print("After the center correction, the cubic adjacent obstruction vanishes on the slice.")


if __name__ == "__main__":
    main()
