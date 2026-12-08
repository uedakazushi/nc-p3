"""Certify the two graded-root families over the generic pure-square window.

The parameter surface and its four position transformations are those of
verify_central_pbw_support_zero_pure_square_surface_group.py.  This file checks
their induced action on all sixteen one-shift roots, and checks the cyclic
sign of every twisted top tensor with six independent coefficient symbols.
It does not establish global component maximality or the AS property.
"""

from collections import deque
from itertools import product

import sympy as sp

from verify_central_pbw_support_zero_pure_square_family import word_classes


ROOTS = tuple(product(range(4), repeat=2))
ROOT_INDEX = {root: index for index, root in enumerate(ROOTS)}
CLOCK = sp.diag(1, sp.I, -1, -sp.I)
SHIFT = sp.zeros(4)
for _index in range(4):
    SHIFT[(_index + 1) % 4, _index] = 1


def root_matrix(root):
    first, second = root
    return CLOCK**first * SHIFT**second


def projectively_equal(first, second):
    pivot = next((row, column) for row in range(4) for column in range(4)
                 if second[row, column] != 0)
    scalar = sp.simplify(first[pivot] / second[pivot])
    return scalar != 0 and all(
        sp.simplify(entry) == 0 for entry in first - scalar * second
    )


def root_actions():
    return (
        lambda x, y: ((x + y) % 4, y),
        lambda x, y: ((y + 1) % 4, (-x - 1) % 4),
        lambda x, y: ((x + 2) % 4, y),
        lambda x, y: (x, (y + 2) % 4),
    )


def check_transport_of_roots():
    """Check s'_j = g_(j+1) s_j g_j^(-1), with position indices modulo 4."""
    zeta = sp.sqrt(2) * (1 + sp.I) / 2
    phase = sp.diag(*(sp.simplify(zeta**(j*j)) for j in range(4)))
    fourier = sp.Matrix(4, 4, lambda row, column: sp.I**(row*column))
    identity = sp.eye(4)
    position_generators = (
        (phase,) * 4,
        tuple(fourier * CLOCK**j * SHIFT**j for j in range(4)),
        (identity, CLOCK**2, identity, CLOCK**2),
        (identity, SHIFT**2, identity, SHIFT**2),
    )
    for positions, action in zip(position_generators, root_actions()):
        inverses = tuple(matrix.inv() for matrix in positions)
        for root in ROOTS:
            source = root_matrix(root)
            expected = root_matrix(action(*root))
            for position in range(4):
                transported = positions[(position + 1) % 4] * source * inverses[position]
                assert projectively_equal(transported, expected)


def check_root_orbits():
    generators = tuple(
        tuple(ROOT_INDEX[action(*root)] for root in ROOTS)
        for action in root_actions()
    )
    identity = tuple(range(len(ROOTS)))
    group = {identity}
    queue = deque([identity])
    while queue:
        current = queue.popleft()
        for generator in generators:
            composite = tuple(generator[current[index]] for index in range(len(ROOTS)))
            if composite not in group:
                group.add(composite)
                queue.append(composite)
    assert len(group) == 192

    remaining = set(range(len(ROOTS)))
    orbits = []
    while remaining:
        representative = min(remaining)
        orbit = {element[representative] for element in group}
        remaining -= orbit
        orbits.append({ROOTS[index] for index in orbit})
    cy_roots = {(x, y) for x, y in ROOTS if x % 2 == 1 and y % 2 == 0}
    assert sorted(map(len, orbits)) == [4, 12]
    assert cy_roots in orbits
    assert set(ROOTS) - cy_roots in orbits
    for root, expected_order in (((1, 0), 48), ((0, 0), 16)):
        index = ROOT_INDEX[root]
        assert sum(element[index] == index for element in group) == expected_order
    return cy_roots


def check_twisted_trace_signs(cy_roots):
    """Check W_a=(1 tensor a^-1 tensor a^-2 tensor a^-3)W coefficientwise."""
    cyclic_order = (0, 1, 3, 2)
    classes = {
        tuple(cyclic_order.index(letter) for letter in word): label
        for word, label in word_classes().items()
    }
    assert len(classes) == 64
    found_cy = set()
    for root in ROOTS:
        first, second = root
        matrix = root_matrix(root)
        assert matrix**4 == (-1)**(first*second) * sp.eye(4)
        maps = []
        for position in range(4):
            power = matrix**(-position)
            columns = []
            for source in range(4):
                targets = [target for target in range(4) if power[target, source] != 0]
                assert len(targets) == 1
                target = targets[0]
                columns.append((target, power[target, source]))
            maps.append(columns)

        # Each label is a separate formal coefficient; no surface equation is used.
        twisted = {}
        for word, label in classes.items():
            output = tuple(maps[position][word[position]][0] for position in range(4))
            factor = sp.prod(maps[position][word[position]][1] for position in range(4))
            assert output not in twisted
            twisted[output] = (label, sp.simplify(factor))
        rotated = {word[1:] + word[:1]: value for word, value in twisted.items()}
        sign = 1 if first*(1-second) % 2 == 0 else -1
        assert rotated.keys() == twisted.keys()
        for word, (label, factor) in rotated.items():
            assert twisted[word][0] == label
            assert sp.simplify(factor - sign*twisted[word][1]) == 0
        # In dimension four, cyclic sign -1 gives Nakayama +I on the original algebra.
        if sign == -1:
            found_cy.add(root)
    assert found_cy == cy_roots


def compute():
    check_transport_of_roots()
    cy_roots = check_root_orbits()
    check_twisted_trace_signs(cy_roots)
    print("Exact 192-element affine root action: two orbits of sizes 4 and 12.")
    print("All sixteen twisted traces: cyclic sign (-1)^(x(1-y)); Nakayama +I on four roots, -I on twelve.")
    print("Parameter stabilizer orders for the two root families: 48 and 16.")


if __name__ == "__main__":
    compute()
