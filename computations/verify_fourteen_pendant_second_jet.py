#!/usr/bin/env python3
"""Use the triple site's second jet at the degree-two vertices of a pendant graph."""

from collections import Counter
from itertools import combinations, combinations_with_replacement

from sympy import Matrix, expand, symbols

from verify_fourteen_five_cycle_second_jet import excludes, second_jet_difference
from verify_fourteen_pendant_first_jet import (
    LAMBDA, OUTWARD, QUOTIENT_ENTRIES, coefficient_branch, quotient_rows, reflect,
    square_images, surviving_patterns, vertex_basis,
)

TRIPLE_REFLECTION = {2: 4, 3: 3, 4: 2, 5: 5}


def local_square_images(i, values, square_chart):
    vectors, images = square_chart
    basis = vertex_basis(i)
    inv = Matrix.hstack(*(vectors[j] for j in basis)).inv()
    return {
        (j, k): (inv * images[tuple(sorted((basis[j], basis[k])))] * inv.T).subs(values, simultaneous=True)
        for j, k in combinations_with_replacement(range(4), 2)
    }


def jet_excludes(i, state, rows, branch, square_chart):
    equations, units, values = branch
    local_images = local_square_images(i, values, square_chart)
    column = rows[i][:, 2].subs(values, simultaneous=True)
    scale = values[LAMBDA[i - 1]]
    x, y = symbols("tangent_x tangent_y")

    if state:
        active = {3 + j for j in range(2) if state & (1 << j)}
        a, c = [values[v] for v in OUTWARD[i]]
        tangent = {
            1: (-column[3], x, a),
            2: (x, -column[4], c),
            3: (-column[3] * c, -column[4] * a, a * c),
        }[state]
        delta = second_jet_difference(local_images, scale, tangent)
        outside = [delta[r - 1, c - 1] for j, (r, c) in enumerate(QUOTIENT_ENTRIES)
                   if j not in active]
        return excludes(equations + outside, units)

    # With a nonzero third column, the tangent uses both used directions
    # and the second difference is proportional to that column.
    delta = second_jet_difference(local_images, scale, (1, x, 0))
    target = [delta[r - 1, c - 1] for r, c in QUOTIENT_ENTRIES]
    minors = [expand(column[r] * target[s] - column[s] * target[r])
              for r, s in combinations(range(6), 2)]
    for entry in sorted(set(column) - {0}, key=str):
        if not excludes(equations + minors, units + [x, entry]):
            return False

    # With a zero third column, the second difference must be zero.
    for tangent, chart_units in (((1, x, 0), [x]), ((x, y, 1), [])):
        delta = second_jet_difference(local_images, scale, tangent, check_first_jet=False)
        if not excludes(equations + list(column) + list(delta), units + chart_units):
            return False
    return True


def main():
    rows = quotient_rows()
    chart = square_images()
    orbits = {min(pattern, reflect(pattern)) for pattern in surviving_patterns(rows)}
    counts = Counter()
    for pattern in sorted(orbits):
        branch = coefficient_branch(pattern, rows)
        for i, image in TRIPLE_REFLECTION.items():
            if (reflect(pattern), image) < (pattern, i):
                continue
            excluded = i != 5 and jet_excludes(i, pattern[i - 1], rows, branch, chart)
            role = {2: "near", 3: "far", 4: "near", 5: "leaf"}[i]
            counts[role, excluded] += 1
            print("".join(map(str, pattern)), i, "excluded" if excluded else "remaining", flush=True)
    assert counts == {
        ("leaf", False): 54,
        ("far", False): 23, ("far", True): 31,
        ("near", False): 60, ("near", True): 41,
    }
    print(sorted(counts.items()))


if __name__ == "__main__":
    main()
