"""Check genus and differential budgets and the smooth ruled-center lattice."""
from itertools import product

# Each (j,i) is a proper double-section intermediate ring of positive
# differential length. The remaining single separated point costs one genus
# unit on a different curve. Curve degrees are positive integers.
mixed = []
for j, i, d, d2 in product(range(2,6), range(1,3), range(1,3), range(1,3)):
    b = min(i,j-2*i)
    if b == 1 and 2*i+b < 4 and (j//2)*d + d2 <= 2:
        mixed.append((j,i,d,d2))
assert mixed == [(3,1,1,1)]
# From 8+c=14m-4m^2 with c positive, 1<=m<=3.
assert [(c,m,7-4*m) for c in (1,2) for m in range(1,4)
        if 8+c == 14*m-4*m*m] == [(2,1,3)]
assert 4 - 2 > 1  # canonical sections vanishing on B versus a four-secant contact
print("PASS: mixed centers, four-secant sections and ruled lattice")
