"""Integer-only special-centre sieve with all higher bidegree classes admitted."""

from itertools import combinations_with_replacement, product

from verify_sectional_seventeen_five_simple_plane_cut_exclusion import (
    Curve, column_line, multiplicity_patterns, plane_cuts,
)


def hypothetical_curves(a, b):
    curves = []
    for u, v, start, end in [(1, 2, 0, a), (2, 1, a, a+b)]:
        if end > start:
            curves.append(Curve(u, v, tuple((1, int(start <= i < end)) for i in range(5)), "fixed"))
    for i in range(5):
        for u, v in ((1, 0), (0, 1)):
            curves.append(Curve(u, v, tuple((int(i == j), 0) for j in range(5)), "ruling"))
    for u, v in product(range(1, 4), repeat=2):
        for orders in multiplicity_patterns(u, v):
            total = sum(m for m, _ in orders)
            if total+sum(n for _, n in orders[:a]) > 2*u+v:
                continue
            if total+sum(n for _, n in orders[a:a+b]) > u+2*v:
                continue
            ordinary = u == v == 1 and total == 3 and all(n == 0 for _, n in orders)
            if ordinary or u+v >= 4:
                curves.append(Curve(u, v, orders, "other"))
    return curves


def survives(curves, counts, exceptional, extra_check=None):
    mult = {j:n for j, n in counts.items() if curves[j].input_degree()}
    mult.update({-i-1:n for i, n in enumerate(exceptional) if n})
    deg = {j:curves[j].input_degree() if j >= 0 else 1 for j in mult}
    p = {j:curves[j].kernel_degree() if j >= 0 else 0 for j in mult}
    assert sum(mult[j]*deg[j] for j in mult) == 8

    def rank_line(group):
        consistent, line = column_line(curves, group)
        if not consistent:
            return False, None
        for j in group:
            if deg[j] == 3:
                c = curves[j]
                if p[j] <= 2 or (c.u == c.v == 2 and all(m == 1 for m, _ in c.orders)):
                    return False, None
        on_line = sum(deg[j] for j in group if j < 0 or curves[j] == line)
        return on_line < 3, line

    for values in product(*(range(1+min(mult[j], 2//deg[j])) for j in mult)):
        residual = dict(zip(mult, values))
        if sum(n*deg[j] for j, n in residual.items()) != 2:
            continue
        if any(n and (p[j] > 3 or 0 < p[j] < deg[j]) for j, n in residual.items()):
            continue
        rest = [j for j in mult if mult[j] > residual[j]]
        for bits in product(range(2), repeat=len(rest)-1):
            first = [j for j, bit in zip(rest, (0, *bits)) if not bit]
            if sum((mult[j]-residual[j])*deg[j] for j in first) != 3:
                continue
            ok_r, r = rank_line(first)
            ok_s, s = rank_line([j for j in rest if j not in first])
            if ok_r and ok_s and (r is None or s is None or r.kernel_intersection(s) == 1):
                if extra_check is None or extra_check(mult, deg, p, residual, first,
                                                      [j for j in rest if j not in first]):
                    return True
    return False


if __name__ == "__main__":
    sizes = []
    for a, b in combinations_with_replacement(range(5), 2):
        if a+b <= 5:
            curves = hypothetical_curves(a, b)
            possible = list(plane_cuts(curves))
            assert not any(survives(curves, *cut) for cut in possible), (a, b)
            sizes.append(len(possible))
    assert sizes == [1010, 369, 107, 49, 69, 189, 72, 39, 74, 29, 49]
    print("Verified the four low-bidegree alternatives for all five-simple centres without sampling.")
