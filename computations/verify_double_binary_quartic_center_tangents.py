"""Check first-order liftability of the quartic center at four residual directions."""

from itertools import product

from flint import nmod_mat
import numpy as np

from verify_binary_component_crossing import PRIME, reduced, sample, tangent_data
from verify_double_binary_transversal import OCTAVIC, marked_directions
from verify_rank_fifteen_opposite_kernels import FIRST, SECOND
from verify_symmetric_center import graded_paths, unit_reduce


def commutator_equations(tensor, modulus):
    tensor = tensor.reshape((4,) * 4)
    relations = []
    for start in range(4):
        rotation = tuple((start + j) % 4 for j in range(4))
        cut = tensor.transpose(rotation).reshape(16, 16)
        rows, pivots = unit_reduce(cut.T, modulus, PRIME)
        assert len(pivots) == 6 and not rows[6:].any()
        relations.append([
            ({divmod(j, 4): int(row[j]) for j in range(16) if row[j]}, 0)
            for row in rows[:6]
        ])

    basis, image = graded_paths(relations, modulus, 5, prime=PRIME, characters=False)
    equations = []
    for start, letter in product(range(4), repeat=2):
        next_start = (start + 1) % 4
        block = np.zeros((56, 140), dtype=np.int64)
        block[:, 35 * start : 35 * (start + 1)] = np.array([
            image(start, word + (letter,)) for word in basis[start, 4, 0]
        ]).T
        block[:, 35 * next_start : 35 * (next_start + 1)] = -np.array([
            image(start, (letter,) + word) for word in basis[next_start, 4, 0]
        ]).T
        equations.append(block)
    return np.vstack(equations)


def main():
    tensor, integral, kernel, inverse = sample(OCTAVIC, 1)
    _, mixed, _ = tangent_data(integral, kernel, inverse)
    u, v = map(reduced, marked_directions())
    modulus = PRIME**2
    base = np.array([
        int(x.p) * pow(int(x.q), -1, modulus) % modulus for x in tensor
    ], dtype=np.int64).reshape(16, 16)

    for axis, quadratic, offset, expected_roots in (
        (u, 691, 570, [356, 653]),
        (v, 664, 546, [135, 874]),
    ):
        roots = [x for x in range(PRIME) if (quadratic * x * x + offset) % PRIME == 0]
        assert roots == expected_roots
        for root in roots:
            direction = root * axis + mixed[FIRST] + mixed[SECOND]
            equations = commutator_equations(base + PRIME * direction, modulus)
            rows, pivots = unit_reduce(equations, modulus, PRIME)
            assert len(pivots) == 135
            assert nmod_mat((rows[135:] // PRIME).tolist(), PRIME).rank() == 0
    print("Quartic center: rank 135 of 140; zero residual rows at all four lifts mod 1009^2.")


if __name__ == "__main__":
    main()
