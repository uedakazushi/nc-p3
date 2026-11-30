"""Check the nonnegative-square integer classes and the residual cubic plane systems."""

from itertools import combinations_with_replacement

from verify_sectional_seventeen_five_centre_quadric_chart import row_basis
from verify_sectional_seventeen_triple_cluster_rank import curve_jets, jets, powers


def check_classes():
    for degree in range(1, 7):
        def patterns(length):
            for values in combinations_with_replacement(range(degree+1), length):
                square = sum(v*v for v in values)
                if square <= degree*degree:
                    yield values, square, sum(values)
        singles = list(patterns(4))
        possible = [(m, n) for m, m2, sm in patterns(6) for n, n2, sn in singles
                    if m2+n2 <= degree**2 and 0 <= 6*degree-2*sm-sn <= 3]
        expected = [((1,)*6, (0, 1, 1, 1))] if degree == 3 else []
        assert possible == expected, (degree, possible)


def check_cubics():
    mons = powers(3)
    sites = [(2, 0), (1, 1), (3, 9), (4, 16)]
    profiles = [(0, 0, (1, 1)), (0, 0, (2,)), (0, 1, (1,)), (0, 2, ()),
                (1, 0, (1,)), (1, 1, ()), (2, 0, ())]
    count = 0
    for k, d, other in profiles:
        chains = [((0, 0), [0, 1], 2+d),
                  ((5, 7 if k == 0 else 25), [10 if k == 2 else 2, 3, 4], 2+k)]
        chains += [((t, t*t), [2*t, 1], n) for t, n in enumerate(other, 6)]
        for drop in range(len(chains)):
            if drop == 0 and d == 0:
                continue  # The double centre p must occur.
            rows = [jets(mons, pt, 0, 0) for pt in sites]
            for i, (pt, slopes, length) in enumerate(chains):
                rows += curve_jets(mons, pt, slopes, length-int(i == drop))
            assert len(rows) == len(row_basis([[int(v) for v in row] for row in rows])) == 9
            count += 1
    assert count == 15


if __name__ == "__main__":
    check_classes()
    check_cubics()
    print("Verified the only moving plane class and all fifteen cubic cluster systems.")
