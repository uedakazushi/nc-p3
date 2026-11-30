"""Check possible moving directions of simple residual lines and the block divisor."""
from itertools import combinations
import sympy as sp

h = (0,2,2,2,1,1,1,1,1)
p = (0,2,2,1,1,1,1,0,0)
allowed = set()
for n in (2,3,4):
    for indices in combinations(range(1,9),n):
        row = set(indices)
        degree = 4 - sum(p[i] for i in row)
        if sum(h[i] for i in row) != 4 or not 1 <= degree <= 2:
            continue
        if degree - 1 < 2*(1-len(row & {1,2})):
            continue
        # The e_i,e_3 fiber contains its late center; V_i excludes its own late.
        if 3 in row or row >= {1,7} or row >= {2,8}:
            continue
        allowed.add(indices)
assert allowed == {(1,j,8) for j in (4,5,6)} | {(2,j,7) for j in (4,5,6)}

L, a, b, c, d, e = sp.symbols("L a b c d e")
bordered = sp.Matrix([[a,b,L*d], [b,c,L*e], [L*d,L*e,0]])
assert sp.expand(bordered.det() + L**2*(a*e**2-2*b*d*e+c*d**2)) == 0
# Slice module with invariant factors (v^2, v, v); retain the genuine
# direction at the residual line also counted as the rank-one line.
multiply_v = sp.zeros(4)
multiply_v[1,0] = 1
assert multiply_v.rank() == 1 and multiply_v**2 == sp.zeros(4)
assert [multiply_v[:,j] != sp.zeros(4,1) for j in (0,2,3)] == [True, False, False]
print("PASS: opposite-side moving line profiles and square divisibility of an isotropic column")
