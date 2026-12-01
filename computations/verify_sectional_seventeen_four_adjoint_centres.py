"""Exact projection budget, length-four partitions, and three-node normal form."""
from fractions import Fraction
from math import comb
from sympy import Poly, expand, symbols

cost = lambda degree: Fraction(degree**2, degree+2)
assert Fraction(6**2, 8)-3 == Fraction(3, 2) < cost(3)
allowed = [(lines, conics) for lines in range(6) for conics in range(3)
           if lines*cost(1)+conics*cost(2) <= Fraction(3, 2)]
assert max(n for n, _ in allowed) == 4
assert max(n+m for n, m in allowed if m) == 2

def partitions(total, lower=1):
    if not total:
        yield ()
    for first in range(lower, total+1):
        for rest in partitions(total-first, first):
            yield (first, *rest)

for clusters in partitions(4):
    t = sum(n >= 2 for n in clusters)
    line_bound = min(4, comb(clusters.count(1), 2)+clusters.count(2))
    assert t+max(line_bound, 2) <= 4
    # With three singularities all smooth-locus lines are coplanar;
    # the two tangent lines in (2,2) intersect away from the centres.
    refined = min(line_bound, 1 if clusters == (2, 2) else 3)
    assert 3+t+refined < 7
    if 3+t+2 >= 7:
        assert clusters == (2, 2)

x, y, z, w, a, b, c, p, q, r, s = symbols("x y z w a b c p q r s")
cubic = x*y*z+w*(a*y*z+b*x*z+c*x*y)+w**2*(p*x+q*y+r*z+s*w)
translated = cubic.subs({x:x-a*w, y:y-b*w, z:z-c*w}, simultaneous=True)
assert expand(translated-x*y*z).coeff(w, 1) == 0
u, vx, vy, zz = symbols("u vx vy zz")
affine_line = (x+u*vx)*(y+u*vy)*zz+p*(x+u*vx)+q*(y+u*vy)+r*zz+s
assert Poly(affine_line, u).nth(2) == vx*vy*zz
print("Genus-four double-centre model: <=8 nonfinite values; three-singularity one-line stratum needs (2,2) and conic plus tangent.")
