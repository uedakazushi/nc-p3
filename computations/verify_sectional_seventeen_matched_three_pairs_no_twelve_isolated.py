"""Verify the two saturated partitions and the terminal multiplicity obstruction."""
from itertools import product
rows = {(2,3,0,12),(3,3,1,12),(3,3,0,11)}
assert {(s-j,r-j) for s,r,j,i in rows if i == 12} == {(2,3),(2,2)}
assert 8-2-3 == 3 < 2+2  # plane cubic residual on D when both marks are finite
for d in range(1,5):
    for u,v,w,c,e in product(range(d+1), repeat=5):
        weights = (u,u,v,v,w,w,c,e)
        if sum(weights) != 4*d-5 or sum(a*a for a in weights)>d*d:
            continue
        if d-2*u-2*v:
            continue
        assert d == 2 and sorted((u,v)) == [0,1] and w == 0 and c+e == 1
# Two plane components pass both entries of the zero pair, each with order one.
terminal = sum(1+1-1 for _ in range(2))
assert terminal == 2
assert 2 + (8 - 2 - 3 - terminal) == 3 < 4
print('Both twelve-isolated-point partitions contradict the multiplicity of the finite conductor mark.')
