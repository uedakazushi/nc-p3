"""Check the quadric base profiles and the transverse discriminant identity."""
from itertools import permutations, product
from sympy import symbols, expand


def partitions(budget, largest=None):
    if budget == 0:
        yield ()
        return
    limit = min(largest or budget, budget)
    for entry in range(1, limit + 1):
        if entry**2 <= budget:
            for tail in partitions(budget - entry**2, entry):
                yield (entry,) + tail


profiles = set()
for a, c in product((1, 2), (0, 1)):
    for m in partitions(2*a*(5-a)-8):
        for n in partitions(4-2*c*c):
            # Use enough zero slots to allow disjoint supports.
            for ns in set(permutations(n + (0,)*len(m))):
                pairs = tuple(sorted(p for p in zip(m + (0,)*len(n), ns) if any(p)))
                if sum(i*j for i, j in pairs) == 3-c*(5-2*a):
                    profiles.add((a, c, pairs))
assert {p for a,c,p in profiles if c == 0} == {((0,1),(1,0),(1,1),(1,1),(1,1))}
assert all(sum(j > 0 for i,j in p) == 2 for a,c,p in profiles if c == 1)
a,b,r,s,t,z = symbols('a b r s t z')
B = ((b*z+s)**2 - 4*t*(z*z+a*z+r)).expand()
disc = B.coeff(z,1)**2 - 4*B.coeff(z,2)*B.coeff(z,0)
assert expand(disc - t*((2*a*b-4*s)**2-4*(a*a-4*r)*(b*b-4*t))) == 0
print("PASS: quadric base profiles and conductor discriminant")
