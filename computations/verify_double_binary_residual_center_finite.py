"""Long residual jets and a saturated degree-eight central quotient."""

import numpy as np

from verify_binary_component_crossing import PRIME as P, reduced, sample, tangent_data
from verify_double_binary_central_quotient_jets import check_jet
from verify_double_binary_quartic_center_second_order import residual_coefficients
from verify_double_binary_transversal import OCTAVIC, marked_directions
from verify_rank_fifteen_opposite_kernels import BOTH, FIRST, PLUS, SECOND, CharacterSystem


def adjacent_jet(coordinates, axis, mixed, tangent, inverse, systems, degree):
    """Solve in the pivot complement and the one distinguished tangent direction."""
    zero = np.zeros((16, 16), dtype=np.int64)
    layers = [{}, {PLUS: coordinates[1] * axis % P, FIRST: mixed[FIRST], SECOND: mixed[SECOND]}]
    # B = X - X D B, where X is the perturbation and D the generalized inverse.
    auxiliary = [{}, dict(layers[1])]

    def nonlinear(order):
        result = {tag: zero.copy() for tag in systems}
        for i in range(1, order):
            for (a, b), x in layers[i].items():
                for (c, d), y in auxiliary[order - i].items():
                    result[a * c, b * d] += (x @ inverse % P) @ y % P
        return {tag: value % P for tag, value in result.items()}

    first = layers[1][FIRST]
    change = (first @ inverse % P @ tangent + tangent @ inverse % P @ first) % P
    derivative = int(systems[FIRST].obstruction(change)[0])
    assert derivative
    for order in range(2, degree + 1):
        if order > 2:
            obstruction = int(systems[FIRST].obstruction(nonlinear(order)[FIRST])[0])
            adjustment = -obstruction * pow(derivative, -1, P) % P * tangent
            layers[-1][PLUS] = (layers[-1][PLUS] + adjustment) % P
            auxiliary[-1][PLUS] = (auxiliary[-1][PLUS] + adjustment) % P
        source = nonlinear(order)
        solved = {tag: systems[tag].solve(value) for tag, value in source.items()}
        solved[PLUS] = (solved[PLUS] + coordinates.get(order, 0) * axis) % P
        layers.append(solved)
        auxiliary.append({tag: (solved[tag] - value) % P for tag, value in source.items()})
    return layers[1:]


def residual_jet(tensor, axis, root, mixed, tangent, inverse, systems, degree):
    coordinates = {1: root}
    for order in range(5, degree + 1):
        def construct():
            layers = adjacent_jet(coordinates, axis, mixed, tangent, inverse, systems, order)
            return layers, residual_coefficients(tensor, layers)

        layers, coefficients = construct()
        assert not any(coefficients[:-1])
        constant = coefficients[-1]
        coordinates[order - 3] = 1
        _, displaced = construct()
        derivative = (displaced[-1] - constant) % P
        assert derivative
        coordinates[order - 3] = -constant * pow(derivative, -1, P) % P
        layers, coefficients = construct()
        assert not any(coefficients)
    # The final parameter along the symmetric tangent is solved one order later.
    return np.array([tensor, *(sum(layer.values()) % P for layer in layers[:-1])])


def main():
    tensor, integral, kernel, inverse = sample(OCTAVIC, 1)
    symmetric, mixed, forms = tangent_data(integral, kernel, inverse)
    tangent = symmetric[np.flatnonzero(forms[0])[0]]
    systems = {tag: CharacterSystem(kernel, tag) for tag in (PLUS, FIRST, SECOND, BOTH)}
    u, v = map(reduced, marked_directions())
    for axis, roots in ((u, (356, 653)), (v, (135, 874))):
        for root in roots:
            tensors = residual_jet(reduced(tensor), axis, root, mixed, tangent, inverse, systems, 18)
            table = check_jet(tensors, bound=8)
            assert table == [(n,) * 4 for n in (4, 10, 20, 30, 36, 34, 20, 0)]
            print("Residual direction", root, "has zero saturated central quotient in degree eight.",
                  flush=True)


if __name__ == "__main__":
    main()
