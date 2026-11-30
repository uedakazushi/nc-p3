"""Exact residual pencils, nodal separation and a forbidden bilinear relation."""
import sympy as sp

from verify_sectional_seventeen_disjoint_cubic_fixed_divisors import (
    factor_candidate, fixed_divisor, pair_norm, residual_coefficients, s, t,
)


def main():
    p = (s*s-t*t)*(s-3*t)
    q = (s*s-4*t*t)*(s-5*t)
    g, d = 20*s*(s-3*t), 17*s*s-45*s*t-8*t*t
    h, f = t*(s-5*t), 2*s*s+3*s*t-17*t*t
    a, b, c, e = sp.Rational(125,6), -sp.Rational(25,18), -sp.Rational(45,4), 1
    assert all((a,b,c,e,a*e-b*c))
    residual = residual_coefficients(p,q)
    xu = sp.cancel(pair_norm(g,residual)/pair_norm(d,residual))
    xv = sp.cancel(pair_norm(h,residual)/pair_norm(f,residual))
    assert sp.cancel(xu-50*(s*s-t*t)/(27*s*s)) == 0
    assert sp.cancel(xv-(s*s-4*t*t)/(45*t*t)) == 0
    assert sp.cancel(xu*(e-c*xv)-(a*xv-b)) == 0
    left = fixed_divisor(g,d,residual,'secant')
    right = fixed_divisor(h,f,residual,'secant')
    assert sp.cancel(left/d).is_Rational and sp.cancel(right/f).is_Rational
    l1,l2 = factor_candidate(p,q,left,right)
    assert sp.cancel(l1/t).is_Rational and sp.cancel(l2/s).is_Rational

    # After removing the diagonal, the two degree-two deck relations meet at the node.
    z,w = sp.symbols('z w')
    deck = []
    for num,den in ((g,d),(h,f)):
        n,k = [v.subs({s:z,t:1}) for v in (num,den)]
        deck.append(sp.cancel((n*k.subs(z,w)-k*n.subs(z,w))/(z-w)))
    node = 11*z*z+9*z-56
    assert sp.cancel(sp.resultant(*deck,w)/node).is_Rational
    assert sp.discriminant(node,z) != 0
    ratio = sp.rem(d.subs({s:z,t:1})*sp.invert(z*f.subs({s:z,t:1}),node,z),node,z)
    assert sp.expand(35*ratio-204+33*z) == 0

    r,k = sp.symbols('r k')
    y = sp.Matrix([r*g,r*d,k*h,k*f])
    end1 = sp.Matrix([g*g,d*d,g*d,0])
    end2 = 36*sp.Matrix([a*h*h+b*f*f,c*h*h+e*f*f,0,h*f])
    x = r*t*end1+k*s*end2
    relation = sp.Matrix([[0,340,-288,-15],[288,0,-340,-800],
                          [0,0,-2700,0],[0,0,1980,0]])
    assert sp.expand((y.T*relation*x)[0]) == 0
    # Three evaluations on the full binary septic system, including infinity.
    assert sp.Matrix([[m.subs({s:i,t:j}) for m in
                       (s**7,s**6*t,t**7)] for i,j in ((1,0),(1,1),(0,1))]).rank() == 3
    print("PASS: secant pair products, cubic completion, node separation and graph syzygy")


if __name__ == '__main__':
    main()
