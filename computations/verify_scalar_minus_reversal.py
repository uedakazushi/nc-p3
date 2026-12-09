#!/usr/bin/env python3
"""Universal scalar-minus reversal decomposition over Q; no source tables.

Verify the 70=55+15 cyclic decomposition and the complete End(V)/scalars
description of its odd summand. The rank-at-least-three statement for a
nonzero odd tensor is proved in the manuscript, not inferred from samples.
"""
import json
from itertools import product
import sympy as s


def certificate():
    words = list(product(range(4), repeat=4))
    index = {q: j for j, q in enumerate(words)}
    rotate = lambda q: q[1:] + q[:1]
    reflect = lambda q: (q[1], q[0], q[3], q[2])

    def orbits(generators):
        remaining = set(words)
        count = 0
        while remaining:
            seed = min(remaining)
            reached, pending = {seed}, [seed]
            while pending:
                q = pending.pop()
                for g in generators:
                    image = g(q)
                    if image not in reached:
                        reached.add(image)
                        pending.append(image)
            remaining.difference_update(reached)
            count += 1
        return count

    assert orbits([rotate]) == 70
    assert orbits([rotate, reflect]) == 55

    def volume(q):
        if len(set(q)) < 4:
            return 0
        return (-1) ** sum(q[a] > q[b] for a in range(4)
                           for b in range(a + 1, 4))

    columns = []
    for a, b in product(range(4), repeat=2):
        v = [sum((-1) ** slot * volume(q[:slot] + (b,) + q[slot + 1:])
                 for slot in range(4) if q[slot] == a) for q in words]
        assert all(v[j] == v[index[rotate(q)]] for j, q in enumerate(words))
        assert all(v[j] == -v[index[reflect(q)]] for j, q in enumerate(words))
        columns.append(v)
    matrix = s.Matrix(columns).T
    assert matrix.to_DM().rank() == 15
    assert matrix * s.Matrix(list(s.eye(4))) == s.zeros(256, 1)
    # The two opposite swaps lie in the dihedral group just used.
    assert all(rotate(reflect(q)) == (q[0], q[3], q[2], q[1]) for q in words)
    assert all(reflect(rotate(q)) == (q[2], q[1], q[0], q[3]) for q in words)
    return dict(field="Q", cyclic_dimension=70, reversal_even_dimension=55,
                reversal_odd_dimension=15, endomorphism_map_rank=15,
                kernel="scalar endomorphisms", both_opposite_swaps=True)


if __name__ == "__main__":
    print(json.dumps({"status": "PASS", **certificate()}, indent=2))
