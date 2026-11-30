"""Verify local discriminants, secant supports and the skew triangle bounds."""
from itertools import combinations, combinations_with_replacement, product
from math import comb
from sympy import Matrix, expand, symbols

t,a,b,c,d,e,f = symbols("t a b c d e f")
motion = Matrix([[a,b,c],[b,d,e],[c,e,f]])
for rank in (1,2):
    diagonal = Matrix.diag(*([1]*rank + [0]*(3-rank)))
    first = expand((diagonal + t*motion).det()).coeff(t,1)
    assert first == (0 if rank == 1 else f)
assert 20-1-4//2 == 17

# A collinear triple on a noncontained line has no repeated two-point span.
supports = [(i,) for i in range(6)] + list(combinations(range(6),2))
for triple in combinations_with_replacement(supports,3):
    union = set().union(*triple)
    if len(union) <= 2 or len(set(triple)) != 3:
        continue
    if all(sum(i in s for s in triple) >= 2 for i in union):
        assert len(union) == 3 and set(triple) == set(combinations(sorted(union),2))
for u,v,w in product((0,1),repeat=3):
    skew = Matrix([[0,u,v],[-u,0,w],[-v,-w,0]])
    if all(any(row) for row in skew.tolist()):
        assert (u,v,w).count(0) <= 1
assert sum(min(6,comb(i+2,2)) for i in range(4)) == 16
assert 7+3+3+3 == 20-4 < 17
print("PASS: two off-vertex singularity budget, secant triangle and all rank bounds")
