"""Exact checks of the normal determinant derivative and chord/projection identify."""
from sympy import Matrix, expand, symbols
s,t,a,b,c,d,k,u,v = symbols("s t a b c d k u v")
M=Matrix([[0,0],[0,k]])+s*Matrix([[a,b],[b,c]])
assert expand(M.det().diff(s).subs(s,0)-a*k)==0
# Parameter translation [s:t] -> [s+t:t]; the chord has both prescribed ends.
p=Matrix([s*s,s*t,t*t])
q=Matrix([(s+t)**2,(s+t)*t,t*t])
line=p.cross(q).applyfunc(lambda z:expand(z/t**2))
assert expand(line.dot(p))==expand(line.dot(q))==0
# The fixed chord at [0:1] has exactly one common root after projection.
B=line.subs({s:0,t:1})
from sympy import gcd_list
assert gcd_list([expand(z) for z in line.cross(B)]) in (s,-s)
print("PASS: normal derivative and primitive quadratic chord with degree-one projection")
