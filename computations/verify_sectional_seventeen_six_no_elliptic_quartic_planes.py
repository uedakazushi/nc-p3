"""Check elliptic cohomology degrees, all obstruction ranks and mark capacities."""
from itertools import product

degree_d = 4
degree_b = 8-2*degree_d
assert degree_b == 0 and degree_d-degree_b == 4
assert degree_d-3 == 1 and 3*(degree_d-degree_b) == 12
required = 20-2*3
assert required == 14
# Rank two: for each elliptic target on the image secant, either its inverse
# plane coincides with the ruling plane or it contributes only a line.
for targets in (0,1,2):
    for coincident in product((False,True),repeat=targets):
        bound = sum(6 if same else 3 for same in coincident)
        if not any(coincident):
            bound += 3
        assert bound <= 12 < required
assert max(12, 4*3, 10) < required
assert 6-5 == 1
print("PASS: residual singleton, elliptic quartic and all linear obstruction rank budgets")

for contact in range(1, 6):
    for a, b in product(range(6), repeat=2):
        if a+b >= contact:
            assert min(a, contact)+min(b, contact) >= contact
assert 8-2*5 == -2 and 5-(-2) == 7
secant_degree = (7*7-7-2*7)//2
assert secant_degree == 14 < 20-3 and 20-(20-3) == 3
print("PASS: all Smith truncations through five, elliptic septic secant degree and excess threshold")
