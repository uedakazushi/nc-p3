"""Exact integer certification of the conic-endpoint base-cluster obstruction."""
from itertools import combinations_with_replacement
from sympy import expand, symbols
profiles = []
for n in range(1,9):
    for ms in combinations_with_replacement((1,2,3), n):
        if sum(ms) <= 8 and sum(x*x for x in ms) <= 10 and sum(ms)+sum(ms[-2:]) >= 11:
            profiles.append(ms)
assert profiles == [(1,1,1,1,1,1,2)]
q,ell,w,z,T,c = symbols("q ell w z T c")
assert expand((z*ell + 2*c*w)**2-z*z*(ell**2-4*c*q)-4*c*(z*z*q+z*w*ell+c*w*w)) == 0
assert expand((w*w*q+w*T*w*ell+c*T*T*w*w)-w*w*(q+T*ell+c*T*T)) == 0
for i in range(1,5):
    for j in range(1,5):
        assert max(i,j) < i+j
print("PASS: projection quadratic, unique joint base budget and last missing cone center")
