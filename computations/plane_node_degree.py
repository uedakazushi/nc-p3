"""Certificate of a split length-24 geometric fiber of the five indices.

The first row is the monic relation of u1. With u5=1, the other rows are
u2,u3,u4 as polynomials in u1. Entries are in order of increasing degree.
Obtained by lexicographic elimination of the two pairs of quadric equations
and u_i*v_i=1. The certificate is checked by direct substitution.
"""
from itertools import combinations
from math import prod

from flint import fq_default_ctx, fq_default_poly_ctx, nmod_poly

P = 1009
WEIGHTS = (15, -105, 280, -315, 126)
TABLE = (
    (1, 445, 598, 925, 958, 714, 436, 285, 227, 901, 915, 669,
     246, 669, 915, 901, 227, 285, 436, 714, 958, 925, 598, 445, 1),
    (651, 142, 499, 797, 825, 942, 1005, 618, 920, 260, 604, 811,
     363, 690, 525, 201, 542, 982, 70, 448, 672, 119, 961, 559),
    (424, 357, 878, 612, 261, 128, 417, 539, 703, 454, 786, 230,
     811, 550, 585, 800, 114, 16, 248, 127, 462, 112, 471, 284),
    (696, 456, 429, 637, 91, 359, 973, 904, 807, 601, 932, 493,
     904, 963, 797, 45, 947, 566, 783, 444, 406, 870, 135, 721),
)


def check_weights():
    assert sum(WEIGHTS) == 1
    assert len({w % P for w in WEIGHTS}) == 5
    assert all(sum(t) % P for i in range(1, 5) for t in combinations(WEIGHTS, i))
    f = nmod_poly(list(TABLE[0]), P)
    assert f.gcd(f.derivative()).degree() == 0
    return sorted(h.degree() for h, e in f.factor()[1])


def fiber():
    check_weights()
    field = fq_default_ctx(P, 4, var="t")
    ring = fq_default_poly_ctx(field)
    samples = []
    for a, e in ring(list(TABLE[0])).roots():
        assert e == 1
        u = [a]+[ring(list(h))(a) for h in TABLE[1:]]+[field.one()]
        assert all(not x.is_zero() for x in u)
        assert all(x != y and x != -y for x, y in combinations(u, 2))
        weights = [prod((x+y)/(x-y) for y in u if y != x) for x in u]
        assert weights == [field(i) for i in WEIGHTS]
        samples.append(u)
    assert len(samples) == 24
    return ring, samples


if __name__ == "__main__":
    print("factor degrees", check_weights())
    _, points = fiber()
    print("geometric points", len(points))
    print("rational first coordinates", sorted(int(u[0]) for u in points if u[0]**P == u[0]))
