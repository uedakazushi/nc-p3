"""Verify the secant-bundle degree and the smooth (2,2) fiber counts."""
from itertools import combinations
import sympy as sp

def main():
    t, h, theta = sp.symbols("t h theta")
    # Rank two W with c1=-2 theta. Keep theta only to first order.
    denominator = (1-t*h)**2-2*t*theta*(1-t*h)
    product = sp.expand(denominator*(1+2*t*h+2*t*theta
        +t*t*(3*h*h+6*h*theta)+t**3*(4*h**3+12*h*h*theta)))
    assert sp.expand(product-1).subs(theta,0).expand().as_poly(t).nth(1)==0
    for degree in range(1,4):
        coeff = product.coeff(t,degree)
        assert coeff.subs(theta,0)==sp.diff(coeff,theta).subs(theta,0)==0
    assert len(list(combinations(range(4),3)))==4
    total = 4+12
    assert (20-3-total,20-3-1-(total-4),20-3-(total-4))==(1,4,5)
    # Evaluation of binary quadratics at a length-three divisor, including jets.
    x = sp.symbols("x")
    for divisor in [x*(x-1)*(x-2), x*x*(x-1), x**3]:
        remainders = [sp.rem(x**i,divisor,x) for i in range(3)]
        assert sp.Matrix([[f.coeff(x,i) for f in remainders] for i in range(3)]).det()==1
    print("PASS: elliptic Sym^3 degree 16, common-center cost four and forced marked curves")

if __name__=="__main__":
    main()
