"""Check the two projections, collision formulas, covers and isogenies."""
from fractions import Fraction as F
from itertools import product

import sympy as sp

from negative_five_points import configuration, from_cluster, from_node


def check(expr):
    assert sp.cancel(expr)==0, expr


def verify_directions():
    q,p,n,t,v,r,s,c = sp.symbols("q p n t v r s c")
    D = q**4
    b,g = -q**5*p,-q**3*n
    first = q+t*v/q+p*v+n*t
    second = 1/q+q*t*v+n*v+p*t
    # At the node the two tangent coordinates are t and v/q^2.
    row2 = (b/D-g)*v/q**2+(g-b)*t/D+(D-1)*t*v/q**2
    row4 = 1-g*v/q**2-b*t/D+D*t*v/q**2
    check(row4-q*second)
    check(row2-row4+first/q)
    check(first.subs({q:-sp.I*q,p:sp.I*p,n:-sp.I*n,v:-v},simultaneous=True)
          + sp.I*first)
    change = {t:(1+c*r)/(1-c*r),v:(1+c*s)/(1-c*s)}
    mult = (1-c*r)*(1-c*s)/2
    a = (p+n)/(q+1/q)
    d = (p-n)/(q-1/q)
    check(mult*(first+second).subs(change)/(q+1/q)-1-c**2*r*s-a*(1-c**2*r*s))
    check(mult*(first-second).subs(change)/(c*(q-1/q))+r+s-d*(s-r))
    h = (q*q-1)/(q*q+1)
    A,V = d**2-1,(a**2-1)/h**2
    check(p*n-1-h**2*(V-A)/(1-h**2))
    check(4/((1-h**2)*(V-A))-(D-1)**2/(4*D*(p*n-1)))
    check((A+V)/(V-A)-(p*p+n*n-q*q-1/q**2)/(2*(p*n-1)))
    print("Two tangent maps, both isolated equations and pinch coordinates agree.")


def verify_five_points():
    choices = [F(n,2) for n in range(-4,7)]
    covers = set()
    count=0
    for a,b,u in product(choices,choices,[-4,-1,1,2,4]):
        z = configuration(a,b,u)
        s = z.classification()
        assert from_cluster(*z.directions())==(z if a!=1 else z.reflect())
        assert z.reflect().classification()==s
        assert z.exchange().classification().period==s.period
        assert z.reflect().closed_point()==z.closed_point()
        assert z.exchange().classification().colliding==s.parabolic
        beta,A,V = z.directions()
        assert s.period==(1 if (1+A)*(1+beta*V)==0 else 2)
        if beta and a!=1:
            assert from_cluster(1/beta,beta*V,beta*A)==z.reflect()
        x,y,scale,w = z.closed_point()
        assert w*w==(x+2)*y*scale**2
        covers.add(z.cover())
        count+=1
    assert len(covers)==5
    for q,p,n in product([2,-2,F(1,2),3],choices,choices):
        if p*n==1:
            continue
        z = from_node(q,p,n)
        assert z==from_node(q,n,p)==from_node(1/F(q),n,p)==from_node(q,-p,-n)
        c = z.classification()
        assert (c.period==1)==(p*p==n*n)
        assert c.colliding==any((p+eps*n)**2==(q+eps/F(q))**2 for eps in (-1,1))
    print(count,"marked configurations, all five cover types.")


def verify_cover():
    f,l,m,x,t = sp.symbols("f l m x t")
    # Basis 1, y1, y2, y3. Column j of table[i] is the product y_i*y_j.
    table = [
        sp.eye(4),
        sp.Matrix([[0,f*l,0,0],[1,0,0,0],[0,0,0,l],[0,0,f,0]]),
        sp.Matrix([[0,0,f*m,0],[0,0,0,m],[1,0,0,0],[0,f,0,0]]),
        sp.Matrix([[0,0,0,l*m],[0,0,m,0],[0,l,0,0],[1,0,0,0]])]
    for a,b in product(table,table):
        assert a*b==sum((c*d for c,d in zip((a*b).col(0),table)),sp.zeros(4))
    trace = sp.Matrix(4,4,lambda i,j:(table[i]*table[j]).trace())
    assert trace.det()==256*(f*l*m)**2
    assert abs(sp.Matrix([[1,i,j,i*j] for i,j in product([-1,1],repeat=2)]).det())==16
    X = x-1-t+t/x
    check(x*(x-1)*(x-t)*(1-t/x**2)**2-X*((X+1+t)**2-4*t))
    for a,k in [(x,2-4*x),(x,4*x-2)]:
        value = a/(a-1)
        check(4*((1+value)/(1-value))**2-k*k)
    print("Associativity, trace determinant, four-branch singularity and isogenies checked.")


def verify_stable_limits():
    eps,v,b,s,d = sp.symbols("eps v b s d")
    a = b*(1+eps)
    w2 = 1+eps*v
    check((w2-1)*(w2-a/b)*(w2-(1-a)/(1-b))
          -eps**3*v*(v-1)*(v+b/(1-b)))
    r = 1-d**2
    for x in [1+d,1-d]:
        check(x+r/x-2)
    check(((s+r/s)/2)**2-r-((s-r/s)/2)**2)

    def cross(a,b,c,d):
        return (c-a)*(d-b)/((c-b)*(d-a))

    check(cross(1+d,1-d,-1-d,-1+d)-r)
    for values in [[-5,-2,-1,1,2,5]]:
        z = [F(v) for v in values]*2
        seq = [cross(*z[i:i+4]) for i in range(6)]
        assert seq==[2,F(9,8),2,F(14,9),F(49,40),F(14,9)]
        assert not any(seq[i:]+seq[:i]==seq for i in range(1,6))
    print("Stable model at ratio one, exceptional cross ratio and a generic stabilizer checked.")


if __name__ == "__main__":
    verify_directions()
    verify_five_points()
    verify_cover()
    verify_stable_limits()
