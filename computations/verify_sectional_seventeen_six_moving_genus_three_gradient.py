"""Check the conormal identity, one-unit budget, positive roots and cusp alternatives."""
from itertools import product
import sympy as sp

u,v,z,a,c = sp.symbols("u v z a c")
F = v**2+a*u*v+c*u**2
gradient = [sp.diff(F,s).subs(v,u*z) for s in (u,v,a,c)]
predicted = [-(2*z+a)*z,2*z+a,u*z,u]
for actual, coefficient in zip(gradient,predicted):
    assert sp.rem(sp.expand(actual-u*coefficient),z*z+a*z+c,z)==0
assert 6-(7-2)==1
roots = [m for m in product(range(2),repeat=5) if sum(m)==3 and sum(x*x for x in m)==3]
assert len(roots)==10
for i,first in enumerate(roots):
    for second in roots[i+1:]:
        assert sum(a*b for a,b in zip(first,second))>=1
pencils = [d for d in range(1,6) if (3*d-2)**2<=5*d*d]
assert pencils==[1,2] and 4*2**2>10
profiles = [(d,la,r,n) for d in pencils for la,r in product(range(2),repeat=2)
            for n in range(3) if la+r<=1 and (not r)==(n==0) and 3-d==2*la+n]
assert profiles==[(1,0,1,2),(1,1,0,0),(2,0,1,1)]
print("PASS: ambient gradient, defect budget, ten root classes and three numerical cusp profiles")
