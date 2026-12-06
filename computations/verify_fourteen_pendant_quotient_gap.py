#!/usr/bin/env python3
"""Exclude scalar line quotients and apply a leaf second-jet obstruction."""

from collections import Counter
from itertools import combinations, combinations_with_replacement

from sympy import Add, Matrix, Poly, expand, symbols

from verify_fourteen_five_cycle_second_jet import excludes, factors, second_jet_difference
from verify_fourteen_pendant_first_jet import (
    LAMBDA, OUTWARD, QUOTIENT_ENTRIES, VERTICES, coefficient_branch, quotient_rows,
    reflect, square_images, surviving_patterns,
)
from verify_fourteen_pendant_second_jet import (
    TRIPLE_REFLECTION, jet_excludes, local_square_images,
)

# Each entry records one center whose quotient is forced scalar.
SCALAR_CENTERS = {
    "10020": (2, 3), "10100": (2, 3), "10120": (2, 3), "10300": (2, 4),
    "11000": (1, 2), "11001": (1, 2), "11011": (1, 2), "11111": (1, 2),
    "12020": (2, 3), "12100": (2, 3), "12120": (2, 3),
    "41010": (1, 5), "41011": (1, 5),
}
LEAF_EXCLUSIONS = {"10030", "40020", "40030", "42030"}
ROLES = {2: "near", 3: "far", 4: "near", 5: "leaf"}


def scalar_conditions(center, square_chart):
    vectors, images = square_chart
    others = tuple(i for i in VERTICES if i not in center)
    basis = (*center, *others[:2])
    inv = Matrix.hstack(*(vectors[i] for i in basis)).inv()
    scale = LAMBDA[basis[2] - 1]
    equations = set()
    for i, j in combinations_with_replacement(basis, 2):
        x, y = vectors[i], vectors[j]
        difference = images[tuple(sorted((i, j)))] - scale * (x * y.T + y * x.T) / 2
        quotient = (inv * difference * inv.T)[2:, 2:]
        equations.update(expand(quotient[r, c]) for r, c in ((0, 0), (0, 1), (1, 1)))
    return sorted(equations - {0}, key=str)


def forced_scalar(branch, conditions):
    equations, units, values = branch
    return all(excludes(equations, units + [value]) for expression in conditions
               if (value := expand(expression.subs(values, simultaneous=True))))


def small_factors(expression):
    variables = sorted(getattr(expression, "free_symbols", ()), key=str)
    if not variables:
        return frozenset()
    if len(Add.make_args(expression)) > 48 or Poly(expression, *variables).total_degree() > 5:
        return frozenset((expression,))
    return factors(expression)


def leaf_branch_excludes(equations, units):
    return excludes(equations, units, factor=small_factors, step_limit=24)


def leaf_jet_excludes(state, rows, branch, square_chart):
    equations, units, values = branch
    images = local_square_images(5, values, square_chart)
    scale = values[LAMBDA[4]]
    used = values[OUTWARD[5][0]]
    matrix = rows[5].subs(values, simultaneous=True)
    retained = [i for i in range(6) if not (state and i == 3)]
    projected = matrix.extract(retained, [1, 2])
    x, y = symbols("leaf_tangent_x leaf_tangent_y")

    def target(s, t):
        tangent = ((-matrix[3, 1] * s - matrix[3, 2] * t, used * s, used * t)
                   if state else (x, s, t))
        delta = second_jet_difference(images, scale, tangent, check_first_jet=False)
        return [delta[r - 1, c - 1] for i, (r, c) in enumerate(QUOTIENT_ENTRIES)
                if i in retained]

    for left, right in projected.tolist():
        if not (left or right):
            continue
        image = target(right, -left)
        for j, entry in enumerate((left, right)):
            if not entry:
                continue
            column = projected.col(j)
            minors = [expand(column[r] * image[s] - column[s] * image[r])
                      for r, s in combinations(range(len(image)), 2)]
            if not leaf_branch_excludes(equations + minors, units + [entry]):
                return False
    return all(leaf_branch_excludes(equations + list(projected) + target(s, t), units)
               for s, t in ((1, y), (y, 1)))


def remaining_marked_orbits(rows, chart, report=None):
    conditions = {center: scalar_conditions(center, chart) for center in set(SCALAR_CENTERS.values())}
    orbits = {min(pattern, reflect(pattern)) for pattern in surviving_patterns(rows)}
    assert len(orbits) == 54
    for pattern in sorted(orbits):
        label = "".join(map(str, pattern))
        branch = coefficient_branch(pattern, rows)
        if label in SCALAR_CENTERS:
            center = SCALAR_CENTERS[label]
            assert forced_scalar(branch, conditions[center]), label
            if report is not None:
                report(label, *center, "scalar quotient")
            continue
        for i, image in TRIPLE_REFLECTION.items():
            if (reflect(pattern), image) < (pattern, i):
                continue
            if i != 5 and jet_excludes(i, pattern[i - 1], rows, branch, chart):
                continue
            if i == 5 and label in LEAF_EXCLUSIONS:
                assert leaf_jet_excludes(pattern[4], rows, branch, chart)
                if report is not None:
                    report(label, i, "leaf second jet excluded")
                continue
            yield pattern, i, branch


def main():
    def report(*fields):
        print(*fields, flush=True)

    counts = Counter(ROLES[i] for _, i, _ in remaining_marked_orbits(quotient_rows(), square_images(), report))
    assert counts == {"leaf": 37, "far": 15, "near": 46}
    print("remaining", sum(counts.values()), sorted(counts.items()))


if __name__ == "__main__":
    main()
