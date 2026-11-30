"""Verify the symmetric conic splitting and enumerate the possible direction lines."""
from itertools import combinations
import sympy as sp

X, Y, Z, b1, b2, c, a = sp.symbols("X Y Z b1 b2 c a", nonzero=True)
block = a*sp.Matrix([[Z,-Y],[-Y,X]])
k = sp.Matrix([b2/a,-b1/a])
cross = sp.Matrix([b1*Y+b2*Z,-b1*X-b2*Y])
assert (block*k-cross).applyfunc(sp.expand) == sp.zeros(2,1)
B = block.row_join(cross).col_join(cross.T.row_join(sp.Matrix([[c]])))
change = sp.eye(3)
change[:2,2] = -k
result = (change.T*B*change).applyfunc(sp.cancel)
assert result[:2,2] == sp.zeros(2,1)
assert sp.expand(B.det() - a**2*(X*Z-Y**2)*result[2,2]) == 0

h = (0,2,2,2,1,1,1,1,1)
p = (0,2,2,1,1,1,1,0,0)
degrees = set()
for selected in combinations(range(4,9),2):
    if not set(selected) & {7,8}:
        continue
    for size in (2,3):
        for points in combinations(range(1,9),size):
            row = set(points)
            kernel = 4-sum(p[i] for i in row)
            if sum(h[i] for i in row)!=3 or kernel-1 < 2*(1-len(row & {1,2})):
                continue
            if 3 in row or not row & {3,*selected}:
                continue
            if kernel < 3:
                assert len(row & {1,2}) == len(row & set(selected)) == 1
                assert bool(row & {7,8}) == (kernel==2)
            else:
                assert kernel==3 and {7,8} <= row
            degrees.add(kernel)
assert degrees == {1,2,3}
print("PASS: constant-congruence conic splitting and the three kernel-degree profiles")
