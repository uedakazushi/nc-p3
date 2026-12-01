"""Exact divisor-class test on all seven triple-centre strata, including special centres."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, product

from verify_sectional_seventeen_triple_centre_plane_cut_exclusion import (
    CUBIC_SITES, WEIGHTS, centre_chains, input_degree, kernel_degree, orders_for,
)


def divisor(degree, sites):
    return degree, tuple(sites.count(i) for i in range(10))


@lru_cache(None)
def intersect(a, b):
    return a[0]*b[0]-sum(x*y for x, y in zip(a[1], b[1]))


def subtract(a, b, coefficient):
    return a[0]-coefficient*b[0], tuple(x-coefficient*y for x, y in zip(a[1], b[1]))


def kernel_class(curve):
    return curve[0], tuple(m if i in CUBIC_SITES else 0 for i, m in enumerate(curve[1]))


PLANE_CUBIC = divisor(3, CUBIC_SITES)
KERNEL_LINES = [divisor(1, pair) for pair in combinations(CUBIC_SITES, 2)]
KERNEL_LINES += [divisor(2, [i for i in CUBIC_SITES if i != j]) for j in CUBIC_SITES]
KERNEL_LINES += [(0, tuple(-int(i == j) for i in range(10))) for j in CUBIC_SITES]


def cluster(k, d, outer, attached):
    # Only the order of the centres is used. An outer point can be on E3, E4 or E5.
    chains = [sites for _, _, sites in centre_chains(k, d, outer)]
    conic = [0, 2, 3, 4, 5, *chains[0][2:], *(6, 7)[:k]]
    for sites, site in zip(chains[6:], attached):
        conic.extend(sites)
        if site:
            chains[site] += sites
    chains = chains[:6]+[sites for sites, site in zip(chains[6:], attached) if not site]
    exceptional = {}
    for sites in chains:
        for j, i in enumerate(sites):
            m = [0]*10
            m[i] = -1
            if j+1 < len(sites):
                m[sites[j+1]] = 1
            exceptional[i] = (0, tuple(m))
    return chains, exceptional, divisor(1, (0, 1, 5)), divisor(2, conic)


def plane_components(chains, exceptional, b, c, d):
    extra = []
    if d == 0:
        for degree, orders in KERNEL_LINES:
            if orders[6] != 1:
                continue  # An extra kernel line meets the exceptional line over o.
            m = list(orders)
            for i in (7, 8, 9):
                m[i] = 1
            line = degree, tuple(m)
            if all(intersect(line, g) >= 0 for g in [b, c, *exceptional.values()] if line != g):
                extra.append(line)
    curves = [b, c]
    for degree in range(1, 7):
        for orders in orders_for(degree):
            g = degree, orders
            p, e = kernel_degree(g), input_degree(g)
            if p <= 0 or (e > p and p != 1) or g in (b, c):
                continue
            if e == 0 and g not in extra:
                continue
            if any(orders[i] < orders[j] for sites in chains for i, j in zip(sites, sites[1:])):
                continue
            if intersect(g, b) < 0 or intersect(g, c) < 0:
                continue
            y = kernel_class(g)
            if any(y != line and intersect(y, line) < 0 for line in KERNEL_LINES):
                continue
            if e == 3 and (p <= 2 or y == PLANE_CUBIC):
                continue  # Neither the residual nor either rank line can receive this component.
            assert intersect(g, g) < 0
            curves.append(g)
    return curves, extra


def plane_cuts(curves, chains, exceptional, value_groups):
    allowed = len(value_groups)-4

    def assemble(degree, first, chosen, orders):
        if sum(any(g in chosen for g in group) for group in value_groups) > allowed:
            return
        if degree == 0:
            coefficients = [m-w for m, w in zip(orders, WEIGHTS)]
            for sites in chains:
                for i, j in zip(sites, sites[1:]):
                    coefficients[j] += coefficients[i]
            if min(coefficients) < 0:
                return
            cut = Counter(chosen)
            cut.update({exceptional[i]:n for i, n in enumerate(coefficients) if n})
            if sum(any(g in cut for g in group) for group in value_groups) <= allowed:
                yield cut
            return
        for j in range(first, len(curves)):
            g = curves[j]
            if g[0] <= degree and all(g == f or intersect(g, f) >= 0 for f in chosen):
                yield from assemble(degree-g[0], j, chosen+(g,),
                                    [x+y for x, y in zip(orders, g[1])])
    return assemble(6, 0, (), [0]*10)


def possible(cut, exceptional):
    positive = [g for g in cut if input_degree(g)]
    zero = [g for g in cut if not input_degree(g)]
    e = {g:input_degree(g) for g in positive}
    p = {g:kernel_degree(g) for g in positive}
    assert sum(e[g]*cut[g] for g in positive) == 8
    if any(e[g] == 2 and not p[g] for g in positive):
        return False

    def pencil(group, residual):
        if sum(e[g] for g in group if p[g] == 0 or e[g] > p[g]) >= 3:
            return False
        moving = (6, WEIGHTS)
        for g in group:
            moving = subtract(moving, g, cut[g]-residual[g])
        for fixed in product(*(range(cut[g]+1) for g in zero)):
            m = moving
            for g, n in zip(zero, fixed):
                m = subtract(m, g, n)
            if intersect(m, m) >= 0 and all(intersect(m, g) >= 0 for g in (*exceptional.values(), *cut)):
                return True
        return False

    for values in product(*(range(1+min(cut[g], 2//e[g])) for g in positive)):
        residual = dict(zip(positive, values))
        if sum(e[g]*residual[g] for g in positive) != 2:
            continue
        if any(n and (p[g] > 2 or 0 < p[g] < e[g]) for g, n in residual.items()):
            continue
        rest = [g for g in positive if cut[g] > residual[g]]
        for bits in product(range(2), repeat=len(rest)-1):
            groups = [[g for g, side in zip(rest, (0, *bits)) if side == i] for i in (0, 1)]
            if sum(e[g]*(cut[g]-residual[g]) for g in groups[0]) == 3:
                if all(pencil(group, residual) for group in groups):
                    return True
    return False


def count(k, d, outer):
    if len(outer) == 2:
        charts = [(0, 0), (0, 2), (2, 3)]
    else:
        charts = [(0,), (2,)] if outer else [()]
    counts = [0, 0]
    for attached in charts:
        chains, ex, b, c = cluster(k, d, outer, attached)
        curves, extra = plane_components(chains, ex, b, c, d)
        groups = [(ex[0],), (b,), (c,), tuple(ex[i] for i in chains[5][:-1])]
        if d == 2 or outer == (2,):
            groups.append((ex[8],))
        for line in [None, *extra]:
            admissible = [g for g in curves if (g not in extra or g == line)
                          and (line is None or g == line or intersect(g, line) >= 0)]
            values = groups if line is None else [*groups, (line,)]
            for cut in plane_cuts(admissible, chains, ex, values):
                counts[0] += 1
                counts[1] += possible(cut, ex)
    return tuple(counts)


if __name__ == "__main__":
    profiles = [(0, 0, (1, 1)), (0, 0, (2,)), (0, 1, (1,)), (0, 2, ()),
                (1, 0, (1,)), (1, 1, ()), (2, 0, ())]
    counts = [count(*profile) for profile in profiles]
    assert counts == [(18, 0), (92, 0), (0, 0), (24, 0), (0, 0), (0, 0), (0, 0)]
    print("Excluded all 134 triple-centre plane divisors in the seven strata, including special centres.")
