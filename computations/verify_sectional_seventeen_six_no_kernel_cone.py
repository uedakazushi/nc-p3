"""Check the cone degree, infinitely near centre counts and jet costs."""

solutions = [(m, d) for m in range(8) for d in (1, 2) if 7 - m == 4*d]
assert solutions == [(3, 1)]
assert 4 + 2*3 - 8 == 2
# 3-n other simple branches, plus the contact orders of the fixed ones.
rows = [(1, (3,)), (2, (2, 2)), (2, (4,))]
assert all(3 - n + sum(orders) == 5 for n, orders in rows)
# Two smooth directions force a fixed plane even if the radial unit varies.
import sympy as sp
s, a, b, u, v, l, k = sp.symbols("s a b u v l k")
r = a*s**2+b*s**3
z = l*r*u*s+k*r*v*s
assert sp.expand(z).coeff(s, 3) == a*k*v+a*l*u
assert sp.expand(r**2).coeff(s, 3) == 0
print("PASS: cone projection, two simple centres, fixed quadratic jet and ramified direction costs")

profiles = []
for m in range(1, 5):
    budget = 14*m - 4*m*m - 8
    for centres in ((1, 1), (1, 1, 1, 1), (2,)):
        if sum(i*i for i in centres) != budget:
            continue
        genera = tuple((-4 + (2+2*e)*m + sum(centres))//2 for e in (0, 1))
        profiles.append((m, centres, genera))
assert profiles == [(1, (1, 1), (0, 1)), (2, (1, 1, 1, 1), (2, 4)), (2, (2,), (1, 3))]
print("PASS: ruling intersections, genera and double-centre elliptic defect budget")

for e in (0, 1):
    for genus, expected in ((2+2*e, (5, 2, 4)), (1+2*e, (6, 4, 0))):
        def push_degree(n):
            chi = 1-e + (n*n*8 - n*(2*genus-10))//2
            return chi - (2*n+1)*(1-e)
        rank_three_degree = push_degree(1)
        relation_degree = 4*rank_three_degree - push_degree(2)
        discriminant_degree = 2*rank_three_degree - 3*relation_degree
        assert (rank_three_degree, relation_degree, discriminant_degree) == expected
print("PASS: both ruling bases and both conic discriminant degrees from surface Riemann-Roch")
