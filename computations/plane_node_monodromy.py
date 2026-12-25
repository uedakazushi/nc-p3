"""Three explicit etale specializations of the unordered-pair cover.

Each table has the same format as in plane_node_degree. Rows are
constant-first. No elimination software is needed to check these witnesses.
"""
from itertools import combinations
from math import lcm, prod

from flint import fq_default_ctx, fq_default_poly_ctx, nmod_poly

from plane_node_trace import P, branch_pair
from plane_node_spectrum import jacobian

SAMPLES = (
    ((41, 15, 31, 34, -120), (
        (1, 282, 234, 953, 962, 390, 327, 914, 544, 283, 426, 924,
         232, 924, 426, 283, 544, 914, 327, 390, 962, 953, 234, 282, 1),
        (645, 916, 750, 126, 226, 1006, 591, 448, 1006, 444, 654, 52,
         845, 41, 32, 30, 1008, 145, 985, 978, 1000, 689, 16, 145),
        (397, 710, 244, 761, 100, 304, 497, 259, 516, 511, 102, 470,
         431, 620, 994, 393, 155, 98, 245, 848, 309, 754, 601, 16),
        (531, 891, 469, 172, 333, 367, 123, 186, 266, 723, 914, 896,
         381, 642, 581, 639, 257, 94, 613, 557, 365, 337, 517, 352),
    )),
    ((47, 32, 35, 25, -138), (
        (1, 742, 310, 899, 906, 451, 43, 270, 343, 305, 4, 233,
         1005, 233, 4, 305, 343, 270, 43, 451, 906, 899, 310, 742, 1),
        (850, 795, 113, 109, 785, 774, 404, 421, 968, 89, 735, 960,
         946, 400, 738, 787, 286, 856, 704, 457, 648, 307, 94, 934),
        (627, 77, 908, 564, 289, 373, 918, 892, 816, 427, 758, 705,
         806, 220, 720, 910, 297, 412, 887, 452, 959, 339, 575, 521),
        (416, 754, 880, 868, 973, 658, 532, 673, 957, 163, 205, 536,
         411, 517, 297, 427, 387, 665, 777, 409, 411, 931, 73, 578),
    )),
    ((30, 14, 16, 10, -69), (
        (1, 450, 312, 929, 929, 445, 73, 675, 824, 153, 671, 97,
         315, 97, 671, 153, 824, 675, 73, 445, 929, 929, 312, 450, 1),
        (360, 94, 434, 946, 748, 885, 77, 942, 213, 116, 723, 409,
         54, 117, 992, 77, 809, 414, 552, 471, 912, 285, 16, 603),
        (44, 565, 773, 79, 275, 107, 521, 813, 781, 890, 389, 679,
         868, 774, 118, 170, 549, 783, 900, 462, 138, 846, 38, 929),
        (984, 601, 327, 632, 255, 225, 590, 984, 745, 255, 998, 744,
         157, 559, 949, 166, 495, 115, 57, 904, 807, 869, 362, 944),
    )),
)


def factors(g):
    assert g.gcd(g.derivative()).degree() == 0
    return sorted(f.degree() for f, _ in g.factor()[1])


def check(w, table):
    assert sum(w) == 1 and len({x % P for x in w}) == 5
    assert all(sum(s) % P for i in range(1, 5) for s in combinations(w, i))
    first = nmod_poly(list(table[0]), P)
    field = fq_default_ctx(P, lcm(*factors(first)), var="t")
    ring = fq_default_poly_ctx(field)
    z = ring.gen()
    roots = ring(list(table[0])).roots()
    assert len(roots) == 24
    observations = []
    for a, e in roots:
        u = [a]+[ring(list(h))(a) for h in table[1:]]+[field.one()]
        assert e == 1 and all(not s.is_zero() for s in u)
        assert all(s != t and s != -t for s, t in combinations(u, 2))
        weights = [prod((x+y)/(x-y) for y in u if y != x) for x in u]
        assert weights == [field(i) for i in w]
        assert not jacobian(u, w).is_zero()
        observations.append(sum(branch_pair(ring, u)))
    values = set(observations)
    assert len(values) == 6 and all(observations.count(s) == 4 for s in values)
    sextic = [int(c) for c in prod(z-s for s in values)]
    cycle = factors(nmod_poly(sextic, P))
    symbol = pow(prod(w), (P-1)//2, P)
    return sextic, cycle, 1 if symbol == 1 else -1


if __name__ == "__main__":
    for weights, rows in SAMPLES:
        print(weights, check(weights, rows))
