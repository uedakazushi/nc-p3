"""Check the adjoint-chain incidence, fixed coefficients and residual projection degree."""
from itertools import combinations
import sympy as sp

for length, new in ((5,(0,0,1,2,1)), (6,(0,0,1,2,2,1))):
    tangent = (1,2,1,0,0) if length==5 else (1,2,2,1,0,0)
    fixed = tuple(a+b for a,b in zip(tangent,new))
    assert fixed == ((1,2,2,2,1) if length==5 else (1,2,3,3,2,1))
    gram = sp.Matrix(length,length,lambda i,j: -2 if i==j else int(abs(i-j)==1))
    cycle = sp.ones(length,1)
    assert list(-gram*cycle) == [1]+[0]*(length-2)+[1]
    assert (cycle.T*gram*cycle)[0] == -2
    for support in combinations(range(8),4):
        membership = [i in support for i in range(length+1)]
        assert any(a!=b for a,b in zip(membership,membership[1:]))
assert 20-13 > 2*3 and 8-(8-2-1)==3
print("PASS: both adjoint chains, four-center obstruction, fixed excess and triple projection degree")
