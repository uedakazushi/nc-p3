"""Check rank-two jet choices and the plane / transverse line interpolation."""
import sympy as sp
from itertools import combinations

s,t,x,y = sp.symbols('s t x y')
J = sp.diag(s,t)
pole = [(0,1),(1,0),(1,1),(1,2)]
jets = [J.subs({s:i,t:j}) for i,j in pole]
old = [sp.Matrix(v) for v in ((0,1),(1,0),(1,3),(3,1))]
def matches(v,w):
    return sp.Matrix.hstack(v,w).det()==0

for marked in combinations(range(4),3):
    roots = {0,1}.intersection(marked)
    if len(roots)==2:
        v=sp.Matrix([1,2])
    else:
        extra=next(i for i in marked if i not in roots)
        v=jets[extra].inv()*old[extra]
    assert sum(matches(jets[i]*v,old[i]) for i in marked)>=2
    good=next(i for i in (0,1) if jets[i]*v!=sp.zeros(2,1))
    assert any(not matches(v,w) and jets[good]*w!=sp.zeros(2,1)
               and matches(jets[good]*v,jets[good]*w)
               for w in (sp.Matrix([1,1]),sp.Matrix([2,1]),sp.Matrix([1,2])))

# Lambda: y=0. T: t=x=0. Intersection (1:0:0:0).
# Plane factors x*w_L and line factors y*w_T agree after scaling
# the columns at their common point. Their product glues with an error y*(t,x).
basis = [sp.Matrix(sp.symbols(f'v{i}_0:4')) for i in range(6)]
w = s*basis[0] + t*basis[1] + x*basis[2] + y*basis[3]
a = x + y
column = a*w + y*(t*basis[4] + x*basis[5])
assert column.subs(y,0)==(x*w).subs(y,0)
assert column.subs({t:0,x:0})==(y*w).subs({t:0,x:0})
assert (column-a*w).applyfunc(sp.expand) == (y*(t*basis[4]+x*basis[5])).applyfunc(sp.expand)
print('Verified all four placements, determinant-root incidence, and linear interpolation.')
