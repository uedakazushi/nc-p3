"""Jet certificates on the four contact families with a distinguished free direction."""

from itertools import combinations, combinations_with_replacement, product
from random import Random
from sympy import Poly

from verify_sectional_seventeen_five_centre_quadric_chart import KNOTS, PRIME, certificate, evaluate, interpolation, row_basis
from verify_sectional_seventeen_five_simple_plane_cut_exclusion import (
    centre_directions, cluster_rows, curves_with_directions, plane_cuts, z, w,
)
from verify_sectional_seventeen_five_simple_special_contacts import survives
from verify_sectional_seventeen_smooth_cubic_projection_pencils import independent_indices, null_basis
from verify_sectional_seventeen_triple_cluster_rank import jets


def residual_possible(curves, mult, deg, p, residual):
    selected = [j for j in mult if residual[j]]
    shared = [j for j in selected if mult[j] > residual[j]]
    exc = [j for j in selected if j < 0]
    moving = [j for j in selected if j >= 0]
    if len(exc) > 1:
        return False
    if exc and shared and not (len(selected) == 1 and residual[exc[0]] == 2 and mult[exc[0]] >= 3):
        return False
    if not exc and shared and any(deg[j] != 1 or p[j] != 1 for j in selected):
        return False
    if exc and moving:
        i = -exc[0]-1
        if any((p[j] == 1 and curves[j].orders[i][1]) or (p[j] == 2 and not curves[j].orders[i][1])
               for j in moving):
            return False
    if len(moving) == 2 and all(p[j] == 1 for j in moving):
        return curves[moving[0]].kernel_intersection(curves[moving[1]]) == 1
    return True


def junction_possible(curves, deg, group, other):
    def meet(x, y):
        if x < 0 and y < 0:
            return 0
        if x < 0 or y < 0:
            return curves[max(x, y)].orders[-min(x, y)-1][1]
        extra = sum(n*q for (_, n), (_, q) in zip(curves[x].orders, curves[y].orders))
        return curves[x].kernel_intersection(curves[y])-extra
    for j in group:
        hits = [k for k in other if meet(j, k) > 0]
        for subset in combinations(hits, deg[j]+1):
            if all(meet(i, k) == 0 for i, k in combinations(subset, 2)):
                return False
    return True


def section_system(curves, mult, residual, group, directions):
    u, v = 3, 3
    m, n = [1]*5, [1]*5
    for j in group:
        coeff = mult[j]-residual[j]
        if j < 0:
            n[-j-1] += coeff
        else:
            c = curves[j]
            u -= c.u*coeff
            v -= c.v*coeff
            for i, (cm, cn) in enumerate(c.orders):
                m[i] -= cm*coeff
                n[i] -= cn*coeff
    if min(u, v) < 0:
        return [], []
    rows = []
    for i, (base, near) in enumerate(zip(m, n)):
        # Both exceptional valuations must hold even for signed residual classes.
        proper = max(0, base, (base+near+1)//2)
        tangent = max(0, base+near-proper)
        rows.extend(cluster_rows(u, v, i, proper, tangent, *directions[i]))
    return list(product(range(u+1), range(v+1))), rows


def section_space_dimension(curves, mult, residual, group, directions):
    monomials, rows = section_system(curves, mult, residual, group, directions)
    return len(monomials)-len(row_basis(rows))


def projection_certificate(curves, mult, residual, groups, directions):
    def sections(mons, rows):
        return [sum(c*z**i*w**j for c, (i, j) in zip(vec, mons))
                for vec in null_basis(rows, len(mons))]

    all_mons = list(product(range(4), repeat=2))
    rows = []
    for group in groups:
        factor = 1
        for j in group:
            if j >= 0:
                c = curves[j]
                mons = list(product(range(c.u+1), range(c.v+1)))
                conditions = [row for i, (m, n) in enumerate(c.orders)
                              for row in cluster_rows(c.u, c.v, i, m, n, *directions[i])]
                equation, = sections(mons, conditions)
                factor *= equation**(mult[j]-residual[j])
        for section in sections(*section_system(curves, mult, residual, group, directions)):
            f = Poly(factor*section, z, w, modulus=PRIME)
            rows.append([int(f.nth(i, j)) for i, j in all_mons])
    assert len(row_basis(rows)) == 3
    mons, conditions = section_system(curves, {}, {}, [], directions)
    rows.extend(null_basis(conditions, len(mons)))
    selected = independent_indices(rows, 6)
    assert len(selected) == 6
    full = [rows[j] for j in selected]
    rng = Random(1145)
    fourth = [rng.randrange(-5, 6) for _ in full]
    assert any(fourth[3:])
    A, *_ = interpolation(1, 2)
    B, *_ = interpolation(2, 1)
    samples = []
    for _ in range(65):
        x, y = rng.randrange(PRIME), rng.randrange(PRIME)
        mon = [x**i*y**j for i, j in all_mons]
        values = [sum(c*d for c, d in zip(row, mon)) % PRIME for row in full]
        last = sum(c*d for c, d in zip(fourth, values)) % PRIME
        a, b = evaluate(A, x, y), evaluate(B, x, y)
        samples.append((values[:3]+[last], [a, a*x, b, b*y]))
    probes = [[rng.randrange(PRIME) for _ in range(4)] for _ in range(55)]
    assert certificate(samples, probes) >= 16


def check_cuts(a, b, directions):
    curves = curves_with_directions(a, b, directions)

    def extra(mult, deg, p, residual, first, second):
        if not (residual_possible(curves, mult, deg, p, residual)
                and junction_possible(curves, deg, first, second)
                and junction_possible(curves, deg, second, first)):
            return False
        dims = [section_space_dimension(curves, mult, residual, group, directions)
                for group in (first, second)]
        if min(dims) < 2:
            return False
        assert dims == [2, 2]
        assert section_space_dimension(curves, mult, residual, first+second, directions) == 1
        projection_certificate(curves, mult, residual, (first, second), directions)
        assignments.append(tuple(sorted((tuple(sorted(first)), tuple(sorted(second))))))
        return True

    admitted = []
    # Visit all assignments, including the two alternatives on the same (0,4) cut.
    def collect(mult, deg, p, residual, first, second):
        extra(mult, deg, p, residual, first, second)
        return False
    for counts, exc in plane_cuts(curves):
        assignments = []
        survives(curves, counts, exc, collect)
        if assignments:
            assert len(assignments) == (2 if (a, b) == (0, 4) else 1)
            admitted.append((tuple((curves[j], n) for j, n in counts.items()), exc))
    return admitted


def tangent_at_last(u, v, points, matched, directions):
    mons = list(product(range(u+1), range(v+1)))
    rows = [jets(mons, KNOTS[i], 0, 0) for i in points]
    for i in matched:
        x, y = directions[i]
        rows.append([x*a+y*b for a, b in zip(jets(mons, KNOTS[i], 1, 0), jets(mons, KNOTS[i], 0, 1))])
    solutions = null_basis(rows, len(mons))
    assert len(solutions) == 1
    coeff = solutions[0]
    expr = sum(c*z**i*w**j for c, (i, j) in zip(coeff, mons))
    linear, base = (z, w) if u == 1 else (w, z)
    f, g = [Poly(expr.coeff(linear, i), base, modulus=PRIME) for i in (0, 1)]
    assert max(f.degree(), g.degree()) == max(u, v) and f.gcd(g).degree() == 0
    point = KNOTS[points[-1]]
    dz, dw = [sum(c*a for c, a in zip(coeff, jets(mons, point, i, j))) for i, j in ((1, 0), (0, 1))]
    return dw % PRIME, -dz % PRIME


def contact_directions(a, b, directions):
    free = a+b
    for x, y in ((1, 0), (0, 1)):
        yield "ruling", (), (x, y)
    groups = [0]*a+[1]*b+[2]*(5-free)
    others = [i for i in range(5) if i != free]
    for size in (1, 2):
        seen = set()
        for ids in combinations(others, size):
            types = tuple(groups[i] for i in ids)
            if types in seen:
                continue
            seen.add(types)
            points = (*ids, free)
            if size == 1:
                yield "pair", types, tangent_at_last(1, 1, points, ids, directions)
                continue
            yield "three_points", types, tangent_at_last(1, 1, points, (), directions)
            for u, v, fixed in ((1, 2, 0), (2, 1, 1)):
                if types != (fixed, fixed):
                    yield (u, v), types, tangent_at_last(u, v, points, ids, directions)


if __name__ == "__main__":
    first, *_ = interpolation(1, 2)
    second, *_ = interpolation(2, 1)
    totals = {}
    exceptions = []
    for a, b in combinations_with_replacement(range(5), 2):
        free = a+b
        if free >= 5:
            continue
        directions = centre_directions(a, b, first, second)
        for kind, types, tangent in contact_directions(a, b, directions):
            for f in (first, second):
                gradient = [evaluate(f.diff(t), *KNOTS[free]) for t in (z, w)]
                assert sum(x*y for x, y in zip(gradient, tangent)) % PRIME
            sample = directions.copy()
            sample[free] = tangent
            cuts = check_cuts(a, b, sample)
            totals[kind] = totals.get(kind, 0)+1
            if cuts:
                exceptions.append((a, b, kind, types))
                assert len(cuts) == 1
                pieces, exc = cuts[0]
                assert sorted((c.u, c.v, mult) for c, mult in pieces) == [(1, 2, 1), (2, 1, 1)]
                fixed = next(c for c, _ in pieces if c.kind == "fixed")
                moving = next(c for c, _ in pieces if c.kind != "fixed")
                assert (fixed.u, fixed.v) == (2, 1)
                assert sum(m for m, _ in moving.orders) == sum(n for _, n in moving.orders) == 3
    assert totals["ruling"] == 18 and totals["pair"] == 18 and totals["three_points"] == 22
    assert totals[1, 2]+totals[2, 1] == 37
    assert exceptions == [(0, 3, (1, 2), (1, 2)), (0, 4, (1, 2), (1, 1)), (1, 3, (1, 2), (0, 1))]
    print("Verified 92 excluded free-contact cases and one residual cut in each of the remaining three.")
