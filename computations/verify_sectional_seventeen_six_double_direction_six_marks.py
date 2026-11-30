"""Check the mark budget, line multiplicities, and the two simple base clusters."""
from collections import Counter
from sympy import Poly, symbols

for missed, extra in ((2, 0), (1, 1)):
    required = 20 - 1 - missed - 13
    assert 3 + extra < required
for last in ("R", "S", "T"):
    multiplicities = Counter({"R": 3, "S": 2})
    multiplicities[last] += 1
    assert (sum(m >= 3 for m in multiplicities.values()) == 2) == (last == "S")
# With L=u and a transverse C=v at either point, the chart u=a,v=a*b
# leaves the base ideal (a,b) after one blowup.
a, b = symbols("a b")
assert [Poly(f/a, a, b).as_expr() for f in (a*a, a*b)] == [a, b]
print("PASS: conic base clusters, two conductor mark budgets, and unique triple lines")
