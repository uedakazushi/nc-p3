"""Check the multiplicity equations for an axis avoiding a contracted conic."""

from itertools import product


def possible_multiplicities(chains, line_centres):
    # Every coefficient in the weighted degree equation is positive.
    for multiplicities in product(range(4), repeat=4):
        if any(
            multiplicities[earlier] < multiplicities[later]
            for chain in chains
            for earlier, later in zip(chain, chain[1:])
        ):
            continue
        line_sum = sum(multiplicities[index] for index in line_centres)
        for strict_line_intersection in range(2):
            adjoint_degree = sum(multiplicities) + line_sum + strict_line_intersection
            if 2 * adjoint_degree - sum(multiplicities) == 3:
                yield multiplicities, strict_line_intersection, adjoint_degree


configurations = [
    (((0, 1, 2, 3),), (0, 1), {(1, 0, 0, 0)}),
    (((0, 1, 2), (3,)), (0, 3), {(1, 0, 0, 0), (0, 0, 0, 1)}),
]
for chains, line_centres, expected in configurations:
    solutions = set(possible_multiplicities(chains, line_centres))
    assert solutions == {(multiplicities, 0, 2) for multiplicities in expected}

print("Both long-chain multiplicity equations give exactly the stated integral-conic candidates.")
