"""Quintic scroll models, their elementary transforms, and conductor degrees."""
from math import gcd
from sympy import Matrix
assert [(a,14*a-5*a*a) for a in range(1,5) if 14*a-5*a*a >= 8] == [(1,9),(2,8)]
for j in (1,3,5):
    form = Matrix([[-j,1],[1,0]])
    E,F = Matrix([1,0]),Matrix([0,1])
    L = E+(5+j)//2*F
    H = L+2*F
    assert L.dot(form*L) == 5 and L.dot(form*H) == 7 and H.dot(form*H) == 9
    for e in (j-1,j+1):
        assert 4-e//2 >= 1
for e,epsilon in ((2,0),(2,1),(4,0)):
    h = 4-e//2
    assert h >= 2 and 1 <= h-1-epsilon <= 2
    assert gcd(h,h-1-epsilon) == 1 and h+e != 2*h
print("PASS: quintic scroll multiplicities, contracted ruling and two-component conductor degrees")
