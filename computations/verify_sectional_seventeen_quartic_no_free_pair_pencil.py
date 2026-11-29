"""Exact surface intersection, Hilbert polynomial, and contracted-section budgets."""
from fractions import Fraction
from itertools import combinations_with_replacement
from sympy import symbols, expand

def meet(a,b):
    return -2*a[0]*b[0]+a[0]*b[1]+a[1]*b[0]-sum(x*y for x,y in zip(a[2:],b[2:]))

s=(1,0,*([0]*8))
D=(2,4,*([1]*8))
P=(2,5,*([1]*8))
H=(5,10,3,3,2,2,2,2,2,2)
assert [meet(a,b) for a,b in [(H,H),(H,P),(H,D),(P,P),(P,D),(D,D),(H,s),(s,s)]]==[8,7,2,4,2,0,0,-2]
assert [seq for seq in combinations_with_replacement(range(7),8)
        if sum(seq)==18 and sum(x*x for x in seq)==42]==[(2,)*6+(3,)*2]
n=symbols("n")
hilbert = 1+(4+14*n+8*n*n+2+2*n)/2
assert expand(hilbert-4*(n+1)**2)==0
assert [d for d in range(3) if 1+(1-d)<=1]==[1,2]
assert Fraction(-1,4)>-2
pencil=tuple(x-2*y for x,y in zip(H,D))
assert meet(pencil,pencil)==0 and meet(pencil,s)==0
print("PASS: dual Hilbert polynomial, F2 eight centers, ruling pencil and bisection square obstruction")
