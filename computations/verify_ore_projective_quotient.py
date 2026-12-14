"""Check the affine conductor and all three incidence curves over QQ."""
from itertools import combinations
import sympy as s


def affine():
    a,b,S,T,p,q,R = s.symbols('a b S T p q R')
    roots = [a,a,b,1/(a*a*b)]
    e,f,g = [sum(s.prod(v) for v in combinations(roots,i)) for i in (1,2,3)]
    vals = {S:a+1/a,T:a*b+1/(a*b)}
    for v in [e+g-S*(2+T), f-S**2+2-2*T, (e-g)**2-(S**2-4)*(2-T)**2]:
        assert not s.cancel(v.subs(vals))
    pp,qq,rr = S*(2+T),S*S-2+2*T,(S**2-4)*(2-T)**2
    assert not s.expand(S**3-(qq+6)*S+2*pp)
    assert not s.expand(rr-((qq+6)*S**2-6*pp*S+pp**2-(qq-2)**2))
    # Compute the conductor via the other roots, and independently
    # as the determinant change between the two cubic power bases.
    factor = -8*(T+2)*(S*S-T-2)**2
    res = s.resultant(R**2+S*R+S**2-q-6,(q+6)*(S+R)-6*p,R)
    assert not s.expand(res.subs({p:pp,q:qq})-factor)
    cubic = S**3-(q+6)*S+2*p
    r = (q+6)*S**2-6*p*S+p**2-(q-2)**2
    columns = [s.Poly(s.rem(r**j,cubic,S),S) for j in range(3)]
    mat = s.Matrix([[c.nth(i) for c in columns] for i in range(3)])
    norm = s.resultant(cubic,-8*((q+2-S**2)/2+2)*(S*S-(q+2-S**2)/2-2)**2,S)
    assert not s.expand(mat.det()**2-norm)
    assert not s.expand((qq-pp**2/16-2).subs(T,S*S-2)+(S*S-4)**2*(S*S+8)/16)
    assert not s.expand((rr-16*(qq+2)).subs(T,S*S-2)-S**4*(S*S-12))
    assert not s.expand((rr-16*(qq+2)).subs(T,-2))
    a1,a2 = (1,1,1,-3),(1,1,-1,-1)
    assert s.Matrix([[sum(i*i for i in v)**2,sum(i**4 for i in v)]
                     for v in (a1,a2)]).det()!=0


def boundary():
    t,B,u,v,x,z = s.symbols('t B u v x z')
    assert not s.expand(t*(u**4+v**4+2*t**2)-t*(u**2+v**2)**2).subs(t,u*v).expand()
    S = -z**2-z**-2
    T = x**4+x**-4
    vals = {t:z**-2,B:(x/z)**4+(1/(x*z))**4}
    assert not s.cancel((-t/(1+t*t)).subs(vals)-1/S)
    assert not s.cancel((B/(1+t*t)**2).subs(vals)-T/S**2)


if __name__=='__main__':
    affine()
    boundary()
    print('PASS: monogenic trace dual, norm of the conductor, three curves and pinch chart')
