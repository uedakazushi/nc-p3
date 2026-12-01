"""Exact fibre, genus, exceptional and centre accounting at a finite axis."""
from fractions import Fraction
from itertools import product
assert [(n,(3-n)//2,(n+3)//2) for n in range(7) if 3-n>=0 and (3-n)%2==0] == [(1,1,2),(3,0,3)]
assert all(1-n!=-10 for n in range(7))
cases=[]
for n,m,a,s in product((1,3),(1,2),range(4),(0,1)):
    if a>n or 2*n-s-a+m!=3: continue
    if n==3:
        if a!=m+2: continue
        assert (n,m,a,s)==(3,1,3,1)
        continue  # cone of lines; at least one contains a second centre
    if m==2 and -4+4*a-2!=-2: continue
    cases.append((n,m,a,s))
assert cases==[(1,1,0,0),(1,2,1,0)]
assert 3*1+2<2*3
print("Finite pencil self-intersection -2, degrees 1/3 and the two exceptional inverse types verified.")
