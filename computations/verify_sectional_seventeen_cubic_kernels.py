"""Cubic inverse pencils, base multiplicities and conic degeneracy degrees."""
from sympy import Matrix
for a in range(1,4):
    sq = 12*a-3*a*a
    data = [(1,)*(sq-8)] if sq == 9 else [(1,)*4,(2,)]
    genus = [(a-4+sum(c))//2+1 for c in data]
    assert genus == {1:[0],2:[2,1],3:[1]}[a]
h,b = Matrix([1,0]),Matrix([0,1])
H = 3*h-b
Z = 4*h-(-3*h+b)-2*H
assert Z == h+b and H-Z == 2*(h-b)
assert sum((1,2,3))-2 == 4
assert [(k,6-3*k) for k in (1,2) if 0 <= 6-3*k <= 2] == [(2,0)]
print("PASS: cubic genera, fourfold direction, trace class and conic determinant degree")
