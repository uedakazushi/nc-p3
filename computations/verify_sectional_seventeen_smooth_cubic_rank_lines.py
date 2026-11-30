"""Compute the two Hilbert-cube budgets with the project's exact localization formula."""

from itertools import combinations
from verify_cofactor_nineteen_clusters import fixed_points, intersection
from verify_sectional_seventeen_six_sextic_triple_points import plane_blowups

for u,v in ((17,281),(31,523)):
    charts = fixed_points(3,3,u,v)
    for _ in range(10):
        a,b,h = charts.pop(0)
        charts.extend([(a,b-a,h-a),(a-b,b,h-b)])
    assert intersection(charts) == 10
    assert intersection(plane_blowups(6,[2]*6+[1]*4,u,v)) == 11
triples = [set(t) for t in combinations(range(5),3)]
assert all(max(len(a&b),len(b&c),len(c&a)) >= 2 for a,b,c in combinations(triples,3))
assert 20-10-(5+2) == 20-11-6 == 3
print("Verified both triple-fibre budgets, the extra contracted-line bound and the three-mark minimum")
assert 27-2 == 25
assert sum(count*(5//need) for count,need in [(1,4),(16,3),(10,2)])==37

from sympy import symbols
from verify_sectional_seventeen_five_centre_quadric_chart import KNOTS, PRIME, evaluate, interpolation

z,w = symbols("z w")
A = interpolation(1,2)[0]
B = interpolation(2,1)[0]
for x,y in KNOTS:
    az,aw = (evaluate(f,x,y) for f in [A.diff(z),A.diff(w)])
    for u,v in KNOTS:
        if (x,y) == (u,v):
            continue
        bz,bw = (evaluate(f,u,v) for f in [B.diff(z),B.diff(w)])
        assert (az*bz*(x-u)**2-aw*bw*(y-v)**2) % PRIME
print("Verified all twenty ordered tangent pairs for the residual conic exclusion")
