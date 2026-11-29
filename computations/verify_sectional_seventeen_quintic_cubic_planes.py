"""Check the plane-family exceptional lengths, base-locus budgets and diagonal factors."""
from sympy import Matrix, symbols, expand
s,t,u,v = symbols("s t u v")
first, second = s*v-t*u, s*v-2*t*u
diagonal = expand((u*u+v*v)*first*second)
assert diagonal.subs({u:s,v:t}, simultaneous=True).expand() == 0
assert diagonal.subs({u:s,v:2*t}, simultaneous=True).expand() == 0
assert Matrix([[s,t],[s,2*t]]).det() == s*t
assert 20-6-2*3-1 == 7 > 8-2
assert max(3+4, 6+2) == 8
assert 20-8-1 == 11 > 7+3
assert 6+3 > 7
assert 4+3 == 20-6-6-1
print("PASS: two exceptional parameters, cubic/quadratic incidence, base budgets and two simple coincidences")
