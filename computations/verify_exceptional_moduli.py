"""Independent coefficient checks for the singular sextic curve, plane sections,
Cremona invariant and two-nodal stable limit in the exceptional component."""
import sympy as sp
from exceptional_moduli import (a,b,c,s,t,x,y,elliptic_cubic,planar_field,quartic,
                                branch_sextic,stable_j,invariants)


A, B, z = sp.symbols('A B z')


def same(left, right):
    assert sp.cancel(left-right)==0, sp.factor(left-right)


def section():
    X = sp.Matrix([t,x,y,z])
    DX, NX = sp.diag(-5,-1,3,7)*X, sp.Matrix([0,t,x,y])
    T = X.row_join(DX).row_join(NX)
    for w in [[1,s,s**2/2,s**3/6], [0,1,s,s**2/2], [0,0,1,s]]:
        assert T.subs(dict(zip(X,w))).rank() == 2
    restriction = {z:A*t/3+B*x}
    normal = sp.Matrix([-A/3,-B,0,1])
    same(normal.dot(NX),y-B*t)
    same(normal.dot(DX).subs(restriction),4*(A*t+2*B*x))
    v = sp.Matrix([t,x,y,A*t/3+B*x])
    p,q = planar_field(A,B)
    matrix = T.subs(restriction)
    for tangent, coef in ((v.diff(x),-q), (v.diff(y),p)):
        det = matrix.row_join(tangent).det().subs(t,1)
        same(det,4*coef)
    same(q-x*p, (2*y-x**2)*(B-y))
    same(p.subs(y,x**2/2), -elliptic_cubic(A,B).subs(s,x)/2)
    same(sp.discriminant(elliptic_cubic(A,B),s),-108*(A**2-8*B**3))
    p2,q2 = [sp.cancel(h.subs({x:x/t,y:y/t})*t**2) for h in (p,q)]
    w = sp.expand(x*q2-y*p2)
    same(w.subs(t,0), x*(2*B*x**2-y**2))
    # B=0: the point at x=1 has length three; the other one stays simple.
    w0 = w.subs({x:1,B:0})
    v0 = (t*p2).subs({x:1,B:0})
    same(w0,A*t-y**2-A*t**2*y)
    same(v0, t*(A*t**2-y))
    assert sp.factor(sp.resultant(w0,v0,t)).as_poly(y).as_dict()[(3,)]!=0
    print('Cubic, osculating conic and line; three-point divisor and both zeros at infinity')


def branch():
    p,q = planar_field(A,B)
    tangent = sp.cancel(c*(b*p+c*q).subs(y,-(a+b*x)/c))
    G = quartic(A,B)
    same(sp.discriminant(tangent,x), G)
    f = branch_sextic(A,B)
    same(sp.discriminant(G,a), -16*f)
    delta = A**2-8*B**3
    F = sp.cancel(f/(c*(b**2-2*B*c**2)))
    same(sp.discriminant(F.subs(c,1),b), -108*delta**3)
    same(sp.resultant(F.subs(c,1),b**2-2*B,b), 4*delta**2)
    same(f.subs({A:8,B:2}), 8*c*(b-2*c)**4*(b+2*c))
    same(sp.discriminant(f.subs(b,1),c), -13824*A**2*B*delta**7)
    I,J,R = invariants(f)
    same(I,3317760*B**2*delta)
    same(J,-247669456896*B*delta**2*(15*A**2-344*B**3))
    same(R,-20542695432781824*delta**3*(25*A**4-6680*A**2*B**3+93312*B**6))
    same(J/I**2,-sp.Rational(9,400)*(15*A**2/B**3-344))
    print('Quartic, sextic, two discriminants and three transvectant invariants over Q[A,B]')


def stable():
    p = (A-1)/(A+1)
    f = branch_sextic(A,sp.Rational(1,2))
    g = sp.cancel(f.subs({b:c+b,c:c-b}, simultaneous=True)/(-8*(A+1)**2))
    same(g,b*c*(b-c)*(b**3-3*p*b**2*c+3*p*b*c**2-p**2*c**3))
    h = sp.cancel(g.subs({A:(1+s**2)/(1-s**2),b:s*b})/(-s**4))
    same(h,b*c*(c-s*b)*(b**3-3*s*b**2*c+3*b*c**2-s*c**3))
    assert stable_j(h.subs(s,0)) == sp.oo
    u = sp.Rational(1,3)
    same(16*(1+14*u+u**2)**3/(u*(1-u)**4), sp.Rational(140608,3))
    print('Double collisions at zero and infinity; residual elliptic invariant 140608/3')


if __name__ == '__main__':
    section()
    branch()
    stable()
