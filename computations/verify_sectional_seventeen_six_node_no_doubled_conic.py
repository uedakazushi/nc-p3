"""Check homaloidal multiplicities and the normalized node fiber length bound."""
from itertools import combinations, combinations_with_replacement
import sympy as sp

profiles = [p for p in combinations_with_replacement(range(6), 8)
            if sum(p)==14 and sum(i*i for i in p)==28]
assert profiles == [(0,2,2,2,2,2,2,2),(1,1,1,2,2,2,2,3)]
assert {t for t in combinations(profiles[-1],3) if sum(t)==7} == {(2,2,3)}
assert {m for m in profiles[-1] if 1+m<=2} == {1}

# With branch orders i,j, quotient by the direct-sum vanishing ideal in the
# node is the equal-constant subspace of the two truncated branch rings.
for i in range(1,6):
    for j in range(1,6):
        relation = sp.zeros(1,i+j)
        relation[0,0], relation[0,i] = 1,-1
        assert len(relation.nullspace()) == i+j-1
print("PASS: input and inverse-net weights, simple exceptional center and nodal conductor lengths")
