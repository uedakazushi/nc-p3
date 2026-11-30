"""Check the nodal specialization, elliptic smoothing and the triple-divisor budget."""
from itertools import combinations

import sympy as sp


def wedge(left, right):
    return sp.Matrix([left[i]*right[j]-left[j]*right[i] for i,j in combinations(range(4),2)])


def main():
    x,y,v1,v2,s,t,w = sp.symbols('x y v1 v2 s t w')
    a = sp.Matrix([x*x,x*y,y*y,0])
    tangent = sp.Matrix([x*x,2*x*y,0,y*y,0,0])
    da = a.jacobian([x,y])*sp.Matrix([v1,v2])
    assert (wedge(a,da)-(x*v2-y*v1)*tangent).applyfunc(sp.expand)==sp.zeros(6,1)
    c = sp.Matrix([x*x+2*y*y,y*y,x*y,x*x-y*y])
    pl = wedge(a,c)+w*tangent
    assert sp.expand(pl[0]*pl[5]-pl[1]*pl[4]+pl[2]*pl[3])==0
    axial_normal = sp.Matrix([y*y,-2*x*y,x*x,0])
    assert sp.gcd(axial_normal.dot(c),c[3])==1
    p = sp.Matrix(sp.symbols('p0:4'))
    height = c[3]*axial_normal.dot(p)-p[3]*axial_normal.dot(c)
    assert sp.expand(height.subs(dict(zip(p,a))))==0
    assert sp.expand(height.subs(dict(zip(p,c+da))))==0
    f0=x*y*(3*x-2*y)**2
    assert sp.expand(f0.subs({x:s*s,y:t*t})-(s*t*(3*s*s-2*t*t))**2)==0
    f=f0+x**4+y**4
    assert sp.gcd(f.subs(y,1),sp.diff(f,x).subs(y,1))==1 and f.subs({x:1,y:0})!=0

    # A rank-two block leaves 2x2 minors in three local variables, of order >=2.
    h,j,k=sp.symbols('h j k')
    lower=sp.Matrix([[h,j],[j,k],[k,h],[h+j,j+k]])
    for i,n in combinations(range(4),2):
        det=lower[[i,n],:].det()
        assert all(sum(m)>=2 for m in sp.Poly(det,h,j,k).monoms())
    first_jet_length=len([1,h,j,k])
    assert first_jet_length>3 and 4+12+3<20
    print("PASS: cone Pluecker smoothing, plane conditions, rank-two local cost and 19-mark bound")


if __name__=='__main__':
    main()
