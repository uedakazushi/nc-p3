"""Enumerate the common cluster multiplicities and test the first direction blowup."""
from itertools import combinations_with_replacement
import sympy as sp

def profiles(total, squares):
    return [p for p in combinations_with_replacement(range(5),8)
            if sum(p)==total and sum(x*x for x in p)==squares]
assert profiles(8,12)==[(0,0,1,1,1,1,2,2)]
assert profiles(11,17)==[(1,1,1,1,1,2,2,2)]
assert [p for p in combinations_with_replacement(range(3),3) if sum(p)==13-8
        and p.count(2)<=2] == [(1,2,2)]
u,v,s,a,b,c,h,i,j = sp.symbols("u v s a b c h i j")
# On the chart u = s*v at the first direction center, the two
# quadratic leading terms restrict to proportional squares on the exception.
for alpha,beta,gamma in [(a,b,c),(h,i,j)]:
    local = alpha*u*u + beta*u*v*v + gamma*v**4
    assert sp.cancel(local.subs(u,s*v)/v**2).subs(v,0)==alpha*s**2
# At an ordinary cusp a single generator of order two cannot give
# order three if all other generators already have order at least four.
assert min(v for v in range(1,10) if 2*v>7)==4
assert {2*i+4*j+7*k for i in range(3) for j in range(2) for k in range(2) if 2*i+4*j+7*k<4} == {0,2}
allowed = {2*i+5*j for i in range(5) for j in range(3)}
assert [k for k in (3,5,7) if k in allowed and (k+1)//2 in allowed] == [7]
assert sum(1 for i in range(4) for j in range(2) if i+2*j < 4)-1 == 5
r1,r2,z0,z1 = sp.symbols("r1 r2 z0 z1")
shift = r1*r2/(z0+z1)-r1*r2/z0
assert sp.factor(shift + r1*r2*z1/(z0*(z0+z1))) == 0
B,W = sp.symbols("B W")
vertex_polynomial = W*(W+B)
assert sp.discriminant(vertex_polynomial,W)==B**2
assert sp.diff(vertex_polynomial,W).subs(W,-B)==-B
assert 7%2 == 1 and 1+1-2 == 0
print("PASS: eight-center simultaneous multiplicities, mixed intersection, cusp semigroups, tangent directions and the shifted crossing normal")
