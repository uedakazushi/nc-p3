"""Compute the five kernel points and second exceptional jets in the quadric chart."""

from itertools import combinations_with_replacement

from verify_sectional_seventeen_coincident_rank_line_contact import coefficients, z, w
from verify_sectional_seventeen_five_centre_quadric_chart import (
    KNOTS, PRIME, evaluate, interpolation, row_basis,
)
from verify_sectional_seventeen_triple_cluster_rank import jets


def check():
    first, *v = interpolation(1, 2)
    second, *u = interpolation(2, 1)
    mons = [(i, j) for i in range(4) for j in range(4)]
    product = coefficients(first*second, mons)
    au = [coefficients(first*f, mons) for f in u]
    bv = [coefficients(second*f, mons) for f in v]
    for a, b in combinations_with_replacement(range(5), 2):
        if a+b > 5:
            continue
        lam = [0 if i < a else i+1 for i in range(5)]
        mu = [0 if a <= i < a+b else 2*i+3 for i in range(5)]
        if b <= 1:
            points = [[l, l*x, m, m*y] for l, m, (x, y) in zip(lam, mu, KNOTS)]
            assert len(row_basis(points)) == 4
        sections = [product]+[[m*c-l*d for c, d in zip(f, g)] for l, m, f, g in zip(lam, mu, au, bv)]
        for i, pt in enumerate(KNOTS):
            az, aw, bz, bw = [evaluate(f.diff(t), *pt) for f in (first, second) for t in (z, w)]
            x, y = (bw*lam[i]-aw*mu[i]) % PRIME, (az*mu[i]-bz*lam[i]) % PRIME
            nx, ny = (0, 1) if x else (1, 0)
            assert (x*ny-y*nx) % PRIME
            matrix = []
            for sec in sections:
                def jet(r, s):
                    return sum(c*d for c, d in zip(sec, jets(mons, pt, r, s)))
                matrix.append([
                    nx*jet(1, 0)+ny*jet(0, 1),
                    x*x*jet(2, 0)+x*y*jet(1, 1)+y*y*jet(0, 2),
                    2*x*nx*jet(2, 0)+(x*ny+y*nx)*jet(1, 1)+2*y*ny*jet(0, 2),
                    sum(x**r*y**(3-r)*jet(r, 3-r) for r in range(4)),
                ])
            expected = 3 if b == 4 and a <= i < a+b else 4
            assert len(row_basis(matrix)) == expected, (a, b, i)


if __name__ == "__main__":
    check()
    print("Verified the noncoplanar kernel centres and all 55 second-exceptional-jet ranks.")
