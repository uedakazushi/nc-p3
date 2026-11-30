"""Enumerate plane factors and test the two rank-one fibres in all seven sextic charts."""

from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product

from verify_sectional_seventeen_coincident_rank_line_contact import weighted_terms
from verify_sectional_seventeen_five_centre_quadric_chart import row_basis
from verify_sectional_seventeen_triple_cluster_rank import powers

# Five proper double sites, their first neighbour p, then o,s,u,v.
WEIGHTS = (2,)*6+(1,)*4
CUBIC_SITES = (0, 1, 2, 3, 4, 6)


def input_degree(curve):
    degree, orders = curve
    return 6*degree-sum(w*m for w, m in zip(WEIGHTS, orders))


def kernel_degree(curve):
    degree, orders = curve
    return 3*degree-sum(orders[i] for i in CUBIC_SITES)


def centre_chains(k, d, other):
    chains = [((0, 0), (0, 1), (0, 5, *range(8, 8+d)))]
    chains.extend((point, (), (j,)) for j, point in enumerate([(2, 0), (1, 1), (3, 9), (4, 16)], 1))
    index = 8+d
    chains.append(((5, 7 if k == 0 else 25), (10 if k == 2 else 2, 3, 4),
                   (6, 7, *range(index, index+k))))
    index += k
    for t, length in enumerate(other, 6):
        chains.append(((t, t*t), (2*t, 1), tuple(range(index, index+length))))
        index += length
    assert index == 10
    return chains


@lru_cache(None)
def orders_for(degree):
    genus_budget = (degree-1)*(degree-2)

    def patterns(size):
        for m in combinations_with_replacement(range(max(2, degree)), size):
            loss = sum(v*(v-1) for v in m)
            if loss <= genus_budget:
                yield m, sum(m), loss

    result = []
    for doubles, md, gd in patterns(6):
        for singles, ms, gs in patterns(4):
            if not 0 <= 6*degree-2*md-ms <= 3 or gd+gs > genus_budget:
                continue
            for a, b in product(sorted(set(permutations(doubles))), sorted(set(permutations(singles)))):
                result.append(a+b)
    return result


@lru_cache(None)
def cluster_rows(degree, point, slopes, orders):
    # Terminal valuation at the j-th blowup has weights (1,j).
    rows = []
    total = 0
    for j, m in enumerate(orders, 1):
        total += m
        if m:
            rows.extend(weighted_terms(powers(degree), point, slopes, total, j))
    return rows


def plane_curves(k, chains):
    candidates = []
    conic_sites = [0, 2, 3, 4, 5, *chains[0][2][2:]]
    for _, _, chain in chains[6:]:
        conic_sites.extend(chain)
    conic_sites.extend((6, 7)[:k])
    for degree in range(1, 7):
        for m in orders_for(degree):
            curve = (degree, m)
            p = kernel_degree(curve)
            if p < 1 or (input_degree(curve) > p and p != 1):
                continue
            if any(m[i] < m[j] for _, _, chain in chains for i, j in zip(chain, chain[1:])):
                continue
            if degree != 1 and m[0]+m[1]+m[5] > degree:
                continue
            if degree != 2 and sum(m[i] for i in conic_sites) > 2*degree:
                continue
            rows = [row for pt, slopes, chain in chains
                    for row in cluster_rows(degree, pt, slopes, tuple(m[i] for i in chain))]
            if len(row_basis(rows)) < len(powers(degree)):
                candidates.append(curve)
    return candidates


def cuts(curves, chains, remaining=6, start=0, chosen=()):
    if remaining:
        for j in range(start, len(curves)):
            degree = curves[j][0]
            if degree <= remaining:
                yield from cuts(curves, chains, remaining-degree, j, chosen+(j,))
        return
    coefficients = [sum(curves[j][1][i] for j in chosen)-w for i, w in enumerate(WEIGHTS)]
    for _, _, chain in chains:
        for i, j in zip(chain, chain[1:]):
            coefficients[j] += coefficients[i]
    if min(coefficients) >= 0:
        yield Counter(chosen), coefficients


def positive_components(curves, chains, counts, coefficients):
    result = [(curves[j], n) for j, n in counts.items() if input_degree(curves[j])]
    for _, _, chain in chains:
        for offset, i in enumerate(chain):
            m = [0]*10
            m[i] = -1
            if offset+1 < len(chain):
                m[chain[offset+1]] = 1
            curve = (0, tuple(m))
            if coefficients[i] and input_degree(curve):
                result.append((curve, coefficients[i]))
    return result


def compatible(components):
    counts = [n for _, n in components]
    degrees = [input_degree(c) for c, _ in components]
    p = [kernel_degree(c) for c, _ in components]
    assert sum(n*e for n, e in zip(counts, degrees)) == 8
    if any(ep == 0 and e == 2 for ep, e in zip(p, degrees)):
        return False  # The smooth exceptional conic has a different plane.

    def spans_plane(group):
        for i in group:
            t, m = components[i][0]
            plane_cubic = t == 3 and all(m[j] == 1 for j in CUBIC_SITES)
            if degrees[i] == 3 and (p[i] <= 2 or plane_cubic):
                return False
        in_common_line = sum(degrees[i] for i in group if p[i] == 0 or degrees[i] > p[i])
        return in_common_line < 3

    for residual in product(*(range(1+min(n, 2//e)) for n, e in zip(counts, degrees))):
        if sum(n*e for n, e in zip(residual, degrees)) != 2:
            continue
        if any(n and ep > 2 for n, ep in zip(residual, p)):
            continue
        rest = [i for i, n in enumerate(counts) if n > residual[i]]
        for bits in product(range(2), repeat=len(rest)-1):
            first = [i for i, bit in zip(rest, (0, *bits)) if not bit]
            if sum((counts[i]-residual[i])*degrees[i] for i in first) != 3:
                continue
            if spans_plane(first) and spans_plane([i for i in rest if i not in first]):
                return True
    return False


if __name__ == "__main__":
    profiles = [(0, 0, (1, 1)), (0, 0, (2,)), (0, 1, (1,)), (0, 2, ()),
                (1, 0, (1,)), (1, 1, ()), (2, 0, ())]
    sizes = []
    for k, d, other in profiles:
        chains = centre_chains(k, d, other)
        curves = plane_curves(k, chains)
        possible = list(cuts(curves, chains))
        assert not any(compatible(positive_components(curves, chains, *cut)) for cut in possible)
        sizes.append(len(possible))
    assert sizes == [106, 79, 112, 74, 106, 93, 124]
    print("Verified zero compatible plane cuts for all seven generic triple-centre strata.")
