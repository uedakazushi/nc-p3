"""Universal five-simple exclusion by the off-plane mark budget and the two line pencils."""

from collections import Counter
from itertools import product

from verify_sectional_seventeen_five_simple_plane_cut_exclusion import Curve, multiplicity_patterns
from verify_sectional_seventeen_five_simple_special_contacts import survives


def intersection(c, d):
    return c.kernel_intersection(d)-sum(n*q for (_, n), (_, q) in zip(c.orders, d.orders))


def candidates(triples, first, second):
    contracted = [Curve(1, 1, tuple((int(i in t), int(i in t)) for i in range(5)), "other")
                  for t in triples]
    curves = []
    for u, v, points in [(1, 2, first), (2, 1, second)]:
        if points:
            curves.append(Curve(u, v, tuple((1, int(i in points)) for i in range(5)), "fixed"))
    for i in range(5):
        for u, v in [(0, 1), (1, 0)]:
            for tangent in (0, 1):
                orders = tuple((int(i == j), tangent*int(i == j)) for j in range(5))
                curves.append(Curve(u, v, orders, "ruling"))
    for u, v in product(range(1, 4), repeat=2):
        for orders in multiplicity_patterns(u, v):
            total = sum(m for m, _ in orders)
            if total+sum(orders[i][1] for i in first) > 2*u+v:
                continue
            if total+sum(orders[i][1] for i in second) > u+2*v:
                continue
            c = Curve(u, v, orders, "other")
            if c.input_degree() or c in contracted:
                curves.append(c)
    return [c for c in curves if all(c == d or intersection(c, d) >= 0 for d in contracted)]


def plane_cuts(curves, budget):
    def extend(u, v, start, chosen, proper, near, collapsed):
        if sum(m >= 2 for m in proper)+collapsed > budget:
            return
        if u == v == 0:
            exceptional = [m+n-2 for m, n in zip(proper, near)]
            if min(proper) >= 1 and min(exceptional) >= 0:
                yield chosen, exceptional, proper
            return
        for j in range(start, len(curves)):
            c = curves[j]
            if c.u > u or c.v > v:
                continue
            if any(j != k and intersection(c, curves[k]) < 0 for k in chosen):
                continue
            m = [x+y for x, (y, _) in zip(proper, c.orders)]
            n = [x+y for x, (_, y) in zip(near, c.orders)]
            new_collapse = c.input_degree() == 0 and j not in chosen
            yield from extend(u-c.u, v-c.v, j, chosen+[j], m, n, collapsed+int(new_collapse))
    return extend(3, 3, 0, [], [0]*5, [0]*5, 0)


def admissible(curves, chosen, exceptional, proper):
    def pencil_test(mult, degree, kernel_degree, residual, first, second):
        for group in (first, second):
            centres = [-j-1 for j in group if j < 0]
            for j in group:
                if j >= 0 and kernel_degree[j] >= 2:
                    base = sum(curves[j].orders[i][1] for i in centres)
                    if degree[j] > kernel_degree[j]-base:
                        return False
            if len(group) == 1 and group[0] < 0:
                i = -group[0]-1
                only_one_secant = all(k == i or m == 1 for k, m in enumerate(proper))
                if only_one_secant and all(curves[k].input_degree() > 0 for k in chosen):
                    return False
        return True

    return survives(curves, Counter(chosen), exceptional, pencil_test)


if __name__ == "__main__":
    one = [(0, 1, 2)]
    cases = [(one, (), ()), (one, (), (3,)), (one, (), (3, 4)), (one, (3,), (4,)),
             (one+[(0, 3, 4)], (), ())]
    counts = []
    for triples, first, second in cases:
        curves = candidates(triples, first, second)
        cuts = list(plane_cuts(curves, len(triples)))
        counts.append(len(cuts))
        assert not any(admissible(curves, *cut) for cut in cuts)
    assert counts == [24, 21, 12, 18, 6]
    print("Checked all 81 divisor multisets and excluded every five-simple assignment.")
