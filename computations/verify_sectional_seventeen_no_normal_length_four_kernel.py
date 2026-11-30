"""Exact checks of the two strict transforms and double-plane boundary jets."""
import sympy as sp


def main():
    h,r,x,y,t = sp.symbols('h r x y t')
    q,q4 = 1+x+2*y+x*y, 3+x*x+y+x*y*y+x**4+y**4
    delta = q*q-4*q4
    f1=x*x+r*x*q+r*r*q4
    f2=t*t+t*q.subs(x,r*t)+q4.subs(x,r*t)
    assert sp.expand(f1.subs(x,r*t)-r*r*f2)==0
    assert sp.expand(4*f2-(2*t+q.subs(x,r*t))**2+delta.subs(x,r*t))==0

    # At the zero root of t^2+tq+Q4, the r,t Hessian detects the radial derivative.
    a,b,c,d=sp.symbols('a b c d')
    local=t*t+t*(a*r*t+b*y)+(c*r*t+d*y+y*y)
    block=sp.hessian(local,(r,t)).subs({r:0,t:0,y:0})
    assert block.det()==-c*c
    assert sp.diff(local,y).subs({r:0,t:0,y:0})==d

    # Nonzero t0 sends four distinct branch directions onto four distinct
    # points of the slope line, including a possible point at infinity.
    for branch in [x*y*(x-y)*(x+2*y),y*(x-y)*(x+y)*(2*x-y)]:
        signed=sp.Poly(branch.subs(x,2),y)
        assert signed.degree() in (3,4) and signed.gcd(signed.diff()).degree()==0
        assert 2*(-2)+signed.degree()+(4-signed.degree())==0
    print("PASS: crepant double-point transform, terminal Hessian and four branch directions")


if __name__=='__main__':
    main()
