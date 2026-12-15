"""Four witnesses on the common kernel locus with X_1 zero, over Q."""
from sympy import Matrix, Rational
from verify_double_site_odd_matrix import system


def tr(a,b,c):
    return Matrix([[a,b],[c,-a]])


def verify():
    v,e=Matrix([1,0]),Matrix([0,1])
    r=Rational
    samples=[
        (v,0,(2,3,7,0),tr(1,r(3,2),r(1,2)),tr(2,1,3),32),
        (v,1,(2,3,8,2),tr(1,r(3,4),r(3,2)),tr(2,2,1),26),
        (v,1,(2,3,5,3),tr(1,r(1,2),r(3,2)),tr(1,0,0),28),
        (e,1,(4,1,5,3),tr(0,1,1),tr(0,2,1),32)]
    for i,(m,d,w,t0,t2,rank) in enumerate(samples):
        U,W=Matrix([[2,3],[4,d]]),Matrix(2,2,w)
        L=[e*v.T,U,W.T,m*e.T]
        T=[t0,tr(2,3,1),t2,tr(6,3,9)]
        assert U.T*m==W.T*v
        assert U.det()!=0 and W.det()!=0
        assert (v*(W*e).T==U*e*m.T)==(i==0)
        if i==1:
            assert W[1,:]==2*U[1,:]
        if i==2:
            assert t2==2*v*m.T-Matrix.eye(2)
        H=system(L,T)[0]
        assert H.to_DM().rank()==rank
        print('PASS over Q: family',i+1,'rank',rank)


def identities():
    """Notation T1 here is the transpose of the first odd matrix in the text."""
    import sympy as s
    l,m=s.Matrix(s.symbols('l:2')),s.Matrix(s.symbols('m:2'))
    v,e=s.eye(2)[:,0],s.eye(2)[:,1]
    U,W=s.Matrix(2,2,s.symbols('u:4')),s.Matrix(2,2,s.symbols('w:4'))
    S,T1,T,T3=[tr(*s.symbols(z+':3')) for z in ['s','a','t','b']]
    A,V,R,q,h=system([e*l.T,U,W.T,m*e.T],[S.T,T1.T,T,T3],check_base=False)
    H=[s.Matrix(h[2*j:2*j+2]) for j in range(4)]
    L=s.Symbol('L')
    b=s.Matrix([q[7],q[10]])
    c=s.Matrix([q[20],q[23]])
    J=tr(*q[:3]).T+L*s.eye(2)
    r1,r3=[s.Matrix([-Z[0,1],2*Z[0,0]]) for Z in [T1,T3]]
    val=A*s.Matrix([*q,0,0,L,0,0,0,0,0])
    upper={T1[1,0]:0,T3[1,0]:0}
    for i,expr in [(3,H[1].dot((J*U+b*r3.T)*H[2])),(1,-H[2].dot((W.T*J+r1*c.T)*H[3])),(2,H[1].dot((J*T-T*J+l*c.T-b*m.T)*H[3]))]:
        vv=0
        for j in range(8):
            vv+=val[8*i+j]*s.prod(H[(i+1+k)%4][(j>>(2-k))%2] for k in range(3))
        diff=(vv.subs({h[0]:1,h[1]:0,**upper})-expr).expand()
        assert diff==0
    C=V.xreplace(dict.fromkeys(q,0))
    D=[H[1].dot(U*H[2]),H[3].dot(W*H[2])]
    G=C.subs({h[0]:1,h[1]:0})
    expected=T1[1,0]*D[0]*m.dot(H[3])-T3[1,0]*D[1]*l.dot(H[1])
    assert (G-expected).expand()==0
    P=l*m.T-l.dot(m)*s.eye(2)/2
    z=s.Symbol('k')
    var=C.subs(dict(zip(S,S+z*P)),simultaneous=True).diff(z)
    wanted=e.dot(H[0])*l.dot(H[1])*m.dot(H[3])*(l.dot(W*H[2])-m.dot(U*H[2]))
    assert (var-wanted+l.dot(m)*R/2).expand()==0
    diag=C.subs({T1[0,0]:1})-C.subs({T1[0,0]:0})
    assert (diag+2*e.dot(H[0])*l.dot(H[1])*v.dot(H[2])*H[3].dot(W*v)-R).expand()==0
    print('PASS: three normal coefficients, two constant variations and restriction.')


if __name__=='__main__':
    identities()
    verify()
