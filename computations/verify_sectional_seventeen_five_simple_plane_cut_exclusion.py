"""Finite jet and plane-component obstruction for every five-simple tangent stratum."""

from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import comb
from typing import NamedTuple

from sympy import symbols

from verify_sectional_seventeen_five_centre_quadric_chart import (
    KNOTS, PRIME, evaluate, interpolation, row_basis,
)
from verify_sectional_seventeen_triple_cluster_rank import jets

z, w = symbols("z w")


class Curve(NamedTuple):
    u: int
    v: int
    orders: tuple
    kind: str

    def input_degree(self):
        return 3*(self.u+self.v)-sum(m+n for m, n in self.orders)

    def kernel_degree(self):
        return 2*(self.u+self.v)-sum(m for m, _ in self.orders)

    def kernel_intersection(self, other):
        return (self.u*other.v+self.v*other.u
                -sum(m*k for (m, _), (k, _) in zip(self.orders, other.orders)))


@lru_cache(None)
def multiplicity_patterns(u, v):
    orders = [(m, n) for m in range(min(u, v)+1) for n in range(m+1)]
    patterns = []
    for values in combinations_with_replacement(orders, 5):
        total_m = sum(m for m, _ in values)
        total_n = sum(n for _, n in values)
        h = 3*(u+v)-total_m-total_n
        p = 2*(u+v)-total_m
        if not 0 <= h <= 3 or (h > p and p != 1):
            continue
        if total_m > min(2*u+v, u+2*v):
            continue
        if sum(m*(m-1)+n*(n-1) for m, n in values) > 2*(u-1)*(v-1):
            continue
        patterns.extend(sorted(set(permutations(values))))
    return patterns


@lru_cache(None)
def cluster_rows(u, v, i, m, n, x, y):
    """Conditions at a proper point and at its prescribed first-neighbour tangent."""
    mons = [(a, b) for a in range(u+1) for b in range(v+1)]
    pt = KNOTS[i]
    rows = [jets(mons, pt, k, d-k) for d in range(m) for k in range(d+1)]
    nx, ny = (0, 1) if x else (1, 0)
    assert (x*ny-y*nx) % PRIME
    for total in range(m, m+n):
        for e in range(m+n-total):
            row = [0]*len(mons)
            for k in range(total+1):
                j = total-k
                factor = sum(comb(k, h)*comb(j, e-h)*x**(k-h)*y**(j-e+h)*nx**h*ny**(e-h)
                             for h in range(max(0, e-j), min(k, e)+1))
                row = [a+factor*b for a, b in zip(row, jets(mons, pt, k, j))]
            rows.append([a % PRIME for a in row])
    return rows


def centre_directions(a, b, first, second):
    directions = []
    for i, pt in enumerate(KNOTS):
        az, aw, bz, bw = [evaluate(f.diff(t), *pt) for f in (first, second) for t in (z, w)]
        lam = 0 if i < a else i+1
        mu = 0 if a <= i < a+b else 3*i+7
        directions.append(((bw*lam-aw*mu) % PRIME, (az*mu-bz*lam) % PRIME))
    return directions


def curves_with_directions(a, b, directions):
    curves = []
    for u, v, start, end in [(1, 2, 0, a), (2, 1, a, a+b)]:
        if end > start:  # Otherwise the input degree would be four.
            orders = tuple((1, int(start <= i < end)) for i in range(5))
            curves.append(Curve(u, v, orders, "fixed"))
    for i in range(5):
        for u, v in ((0, 1), (1, 0)):
            tangent = directions[i][0 if u else 1] % PRIME == 0
            orders = tuple((int(i == j), int(tangent and i == j)) for j in range(5))
            curves.append(Curve(u, v, orders, "ruling"))
    for u, v in product(range(1, 4), repeat=2):
        for orders in multiplicity_patterns(u, v):
            total_m = sum(m for m, _ in orders)
            if total_m+sum(n for _, n in orders[:a]) > 2*u+v:
                continue
            if total_m+sum(n for _, n in orders[a:a+b]) > u+2*v:
                continue
            rows = [row for i, (m, n) in enumerate(orders)
                    for row in cluster_rows(u, v, i, m, n, *directions[i])]
            if len(row_basis(rows)) < (u+1)*(v+1):
                curves.append(Curve(u, v, orders, "other"))
    return curves


def curve_candidates(a, b, first, second):
    return curves_with_directions(a, b, centre_directions(a, b, first, second))


def plane_cuts(curves, u=3, v=3, start=0, chosen=()):
    if u == v == 0:
        total_m = [sum(curves[j].orders[i][0] for j in chosen) for i in range(5)]
        total_n = [sum(curves[j].orders[i][1] for j in chosen) for i in range(5)]
        exceptional = [m+n-2 for m, n in zip(total_m, total_n)]
        if min(total_m) >= 1 and min(exceptional) >= 0:
            yield Counter(chosen), exceptional
        return
    for j in range(start, len(curves)):
        c = curves[j]
        if c.u <= u and c.v <= v:
            yield from plane_cuts(curves, u-c.u, v-c.v, j, chosen+(j,))


def column_line(curves, indices):
    """Return consistency and the forced common kernel line, if identified."""
    forced = {j for j in indices if j >= 0 and curves[j].input_degree() > curves[j].kernel_degree()}
    centres = [-j-1 for j in indices if j < 0]
    for j, c in enumerate(curves):
        if c.kind == "fixed" and sum(c.orders[i][1] for i in centres) >= 2:
            forced.add(j)
    if len(forced) > 1:
        return False, None
    if not forced:
        return True, None
    line_id = next(iter(forced))
    line = curves[line_id]
    assert line.kernel_degree() == 1
    if any(not line.orders[i][1] for i in centres):
        return False, None
    for j in indices:
        if j >= 0 and j != line_id:
            c = curves[j]
            if c.kernel_degree()-c.kernel_intersection(line) != c.input_degree():
                return False, None
    return True, line


def allowed_partition(curves, counts, exceptional):
    # Negative component indices represent the five exceptional curves.
    weights = {j:n*curves[j].input_degree() for j, n in counts.items() if curves[j].input_degree()}
    weights.update({-i-1:n for i, n in enumerate(exceptional) if n})
    assert sum(weights.values()) == 8
    for i, n in enumerate(exceptional):
        if n == 2:
            companions = [None]
        elif n == 1:
            companions = [j for j, mult in counts.items()
                          if mult == curves[j].input_degree() == 1 and curves[j].kind == "fixed"
                          and not curves[j].orders[i][1]]
        else:
            continue
        for companion in companions:
            rest = [j for j in weights if j not in (-i-1, companion)]
            for bits in product(range(2), repeat=len(rest)-1):
                first = [j for j, bit in zip(rest, (0, *bits)) if not bit]
                if sum(weights[j] for j in first) != 3:
                    continue
                ok_r, line_r = column_line(curves, first)
                ok_s, line_s = column_line(curves, [j for j in rest if j not in first])
                if ok_r and ok_s and (line_r is None or line_s is None
                                      or line_r.kernel_intersection(line_s) == 1):
                    return True
    return False


if __name__ == "__main__":
    first, *_ = interpolation(1, 2)
    second, *_ = interpolation(2, 1)
    sizes = []
    for a, b in combinations_with_replacement(range(5), 2):
        if a+b <= 5:
            curves = curve_candidates(a, b, first, second)
            cuts = list(plane_cuts(curves))
            assert not any(allowed_partition(curves, *cut) for cut in cuts), (a, b)
            sizes.append(len(cuts))
    assert sizes == [0, 4, 14, 34, 69, 9, 19, 39, 74, 29, 49]
    print("Verified zero compatible plane cuts for all eleven generic five-simple centre strata.")
