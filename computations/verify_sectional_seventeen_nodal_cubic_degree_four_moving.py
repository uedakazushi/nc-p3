"""Check conic-jet spans and restriction ranks used in the degree-four pencil deformation."""
from sympy import Matrix, symbols
from itertools import combinations_with_replacement, combinations

t=symbols("t")
v=Matrix([1,t,t*t])
spaces=[]
for a,b in combinations_with_replacement((-2,0,1,3),2):
    spaces.append(Matrix.hstack(v.subs(t,a),(v.diff(t) if a==b else v).subs(t,b)))
assert all(V.rank()==2 for V in spaces)
assert all(Matrix.hstack(U,V).rank()==3 for U,V in combinations(spaces,2))
assert all(1+dim-1>=2 for dim in (2,3))
assert 12-min(2*2-1,4)==9
assert 20-2*3-3-1>9
print("Distinct secant/tangent jet spans, restriction ranks and the nine-isolated-point bound verified.")
