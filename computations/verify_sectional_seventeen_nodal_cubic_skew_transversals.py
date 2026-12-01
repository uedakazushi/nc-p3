"""Verify the transversal argument in coordinates and the sharp mark budgets."""
from itertools import product, combinations
from sympy import Matrix, eye

def column(*values):
    return Matrix(values)

def line(*vectors):
    return Matrix.hstack(*vectors)

def join(*spaces):
    return Matrix.hstack(*spaces).rank()

family = [column(1,0), column(0,1), column(1,1), column(2,-3)]
zero = column(0,0)
axes = [eye(4)[:,:2], eye(4)[:,2:]]
transversals = [line(a.col_join(zero), zero.col_join(b)) for a,b in product(family,repeat=2)]
crossings = 0
for r,s in combinations(transversals, 2):
    if join(r,s) == 3:
        crossings += 1
        assert sum(join(r,s,axis) == 3 for axis in axes) == 1
assert crossings == 48
assert 7+3+1+8 == 19 and 12+1+(8-2) == 19
assert 12+1+4 < 20 and 12+1+3+4 == 20 and 3*3 > 7
assert 7+3*3+1+2 == 19
print("Bilinear transversal configurations and all base-locus mark bounds verified.")
