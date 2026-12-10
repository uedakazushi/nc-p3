#!/usr/bin/env python3
"""A universal opposite-symmetry identity, independent of external tables.

Use letters x,y,z,u. The z-containing coefficients on x,y,z are symmetric;
the pure x,y coefficients are cyclic; uuxy is alternating in x,y and uxuy
is symmetric. All remaining mixed-u patterns vanish. This 21-dimensional
linear space becomes bisymmetric after the sign of u is changed at slots
2,3. No rank, Koszul, AS or component claim follows from this check alone.
"""
from itertools import combinations_with_replacement, product
import json


WORDS = list(product(range(4), repeat=4))
INDEX = {word: j for j, word in enumerate(WORDS)}


def rotations(word):
    return {word[j:] + word[:j] for j in range(4)}


def verify():
    basis = []
    for triple in combinations_with_replacement(range(3), 3):
        target = tuple(sorted((2,) + triple))
        basis.append([int(tuple(sorted(q)) == target) for q in WORDS])
    binary_orbits = sorted({min(rotations(q)) for q in product(range(2), repeat=4)})
    for word in binary_orbits:
        orbit = rotations(word)
        basis.append([int(q in orbit) for q in WORDS])
    positive, negative = rotations((3, 3, 0, 1)), rotations((3, 3, 1, 0))
    assert positive.isdisjoint(negative)
    basis.append([int(q in positive) - int(q in negative) for q in WORDS])
    for a, b in combinations_with_replacement(range(2), 2):
        orbit = rotations((3, a, 3, b))
        basis.append([int(q in orbit) for q in WORDS])
    basis.append([int(q == (3, 3, 3, 3)) for q in WORDS])
    assert len(basis) == 21
    supports = [{j for j, c in enumerate(v) if c} for v in basis]
    assert all(supports)
    assert all(supports[i].isdisjoint(supports[j])
               for i in range(21) for j in range(i))
    for tensor in basis:
        assert all(c == tensor[INDEX[q[1:] + q[:1]]] for q, c in zip(WORDS, tensor))
        moved = [c * (-1) ** ((q[2] == 3) + (q[3] == 3))
                 for q, c in zip(WORDS, tensor)]
        for q, c in zip(WORDS, moved):
            assert c == moved[INDEX[q[2], q[1], q[0], q[3]]]
            assert c == moved[INDEX[q[0], q[3], q[2], q[1]]]
    return {"status": "PASS", "coefficient_ring": "Z", "basis_dimension": 21,
            "coefficients_checked_per_basis": 256, "opposite_changes": [1, 1, 1, -1],
            "slots": [2, 3], "all_linear_combinations": True,
            "AS_or_component_membership_inferred": False}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
