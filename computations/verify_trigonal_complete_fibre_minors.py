"""Verify the normalization Fitting minors, saturation exponent, and both conic outcomes."""
from itertools import combinations

from sympy import Matrix, Poly, expand, symbols

s, k, a, b, A, B, C, D = symbols('s k a b A B C D')


def columns(h, j):
    mul_w = Matrix([[0, D], [1, C]])
    first = [Matrix([k, -s**h]), Matrix([-A, a]), Matrix([-B, s**j*b])]
    return first + [mul_w*v for v in first]


def bracket(v, w):
    return expand(v[0]*w[1]-v[1]*w[0])


def order(v):
    p = Poly(expand(v), s)
    return float('inf') if p.is_zero else min(e[0] for e in p.monoms())


for h,j in [(1,0),(2,0),(3,0),(1,1),(1,2),(2,1),(3,1)]:
    g = min(h,j)
    vs = columns(h,j)
    q = [k*a-s**h*A, s**(j-g)*k*b-s**(h-g)*B, k**2-s**h*k*C-s**(2*h)*D, a*B-s**j*b*A]
    sel = [(0,1),(0,2),(0,3),(1,2)]
    for i,(u,v) in enumerate(sel):
        assert expand(bracket(vs[u],vs[v]) - (s**g if i==1 else 1)*q[i])==0
# Working fibre specializations of the relation presentation; sample h=2,j=1.
# Whether the ideal is saturated on the total family is the geometric theorem,
# these exact examples just check the independent Smith/valuation criterion.
def example(inp):
    v = [t.subs(inp) for t in columns(2,1)]
    z = min(order(bracket(c,d)) for c,d in combinations(v,2))
    q1=bracket(v[0],v[1]); q2=expand(bracket(v[0],v[2])/s)
    q3=bracket(v[0],v[3]); f=bracket(v[1],v[2])
    y=min(order(t) for t in (q1,q2,q3,f))
    assert (y==z-1) == (order(bracket(v[0],v[2]))==z)
    return (z,y)

assert example({k:s,a:0,b:1,A:0,B:0,C:0,D:1})==(2,1)
assert example({k:2*s**2,a:s,b:1,A:0,B:s,C:0,D:1})==(2,2)
print('All four minors checked for 7 survivor local profiles; both conic length outcomes verified.')
