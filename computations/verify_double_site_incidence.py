"""Minors and transverse quadrics over Q on the charts specified in the text."""
import sympy as s
from verify_double_site_odd_matrix import system

a,b,c,d,x,y,h,k=s.symbols('a b c d x y h k')
swap=s.Matrix([[0,1],[1,0]])
delta=(a-c)*(b-d)
rows=[0,2,3,4,8,9,10,13]
cols=[0,2,3,4,6,7,9,11]


def residual(P,R,H):
    T=[a*H.T,b*H.T,c*H,d*H]
    M=system([s.eye(2),P,P*R,R],T)[0]
    j=list(range(12,26))+[30,31]
    l=[v for v in range(32) if v not in j]
    U=M[16:,j]
    assert not U.free_symbols and abs(U.det())==16
    return (M[:16,l]-M[:16,j]*U.inv()*M[16:,l]).expand()


def complement(i,n):
    return [t for t in range(n) if t not in i]


def schur(F,i,j,det):
    u,v=complement(i,F.rows),complement(j,F.cols)
    pivot=F[i,j]
    assert s.cancel(pivot.det(method='domain-ge')-det)==0
    return (F[u,v]-F[u,j]*pivot.inv(method='DM')*F[i,v]).applyfunc(s.cancel)


def diagonal():
    F=residual(s.eye(2),s.diag(x,y),s.diag(1,-1))
    parts=[([1,2,4,9,10,12],[1,2,3,7,8,9],9,15,3,13,x,y),
           ([3,5,6,11,13,14],[0,4,5,6,10,11],0,12,6,14,y,x)]
    for i,j,p,q,r,t,X,Y in parts:
        assert F[:,p]==(-1 if X==y else 1)*F[:,q]
        assert F[:,r]==(-1 if X==y else 1)*F[:,t]
        assert F[i,complement(j+[q,t],16)]==s.zeros(6,8)
        G=F[i,j]
        assert s.cancel(G.det()-16*X**4*delta**2)==0
        I=[0,1,3,4]
        J,z=([0,1,3,5],-x**2*y**2) if X==x else ([0,1,3,4],y**4)
        S=schur(G,I,J,z)
        for u in S:
            denom=s.cancel(u/delta).as_numer_denom()[1]
            assert len(s.Poly(denom,x,y).terms())==1
    assert F[[0,7,8,15],:]==s.zeros(4,16)
    print('PASS: two diagonal blocks, unit pivots and remaining factors.')


def nilpotent():
    F=residual(swap,s.Matrix([[0,x],[x,y]]),s.Matrix([[0,1],[0,0]]))
    S=schur(F,rows,cols,-16*x**8).applyfunc(lambda v:s.cancel(v/delta))
    I,J=[0,1,4,7],[0,3,4,7]
    assert S[complement(I,8),:]==s.zeros(4,8)
    assert S[:,complement(J,8)]==s.zeros(8,4)
    assert S[I,J].det() in [-1,1]
    assert all(len(s.Poly(u.as_numer_denom()[1],x).terms())==1 for u in S)
    print('PASS: nilpotent residual supported on an invertible four by four.')


def vertex():
    # The second-order Schur coefficient along the pair of difference columns.
    F=residual(swap,x*swap,s.Matrix([[0,h],[k,0]])).subs({a:1,b:1,c:0,d:0})
    t=s.Symbol('t')
    F=F.subs({h:t*h,k:t*k})
    F0,F1,F2=[F.applyfunc(lambda v:v.expand().coeff(t,i)) for i in range(3)]
    i,j=rows,cols
    U=F0[i,j]
    assert U.det()==-16*x**8
    E=s.eye(16)
    L=E[complement(i,16),:]-F0[complement(i,16),j]*U.inv()*E[i,:]
    R=E[:,complement(j,16)]-E[:,j]*U.inv()*F0[i,complement(j,16)]
    assert (L*F0).expand()==s.zeros(8,16) and (F0*R).expand()==s.zeros(16,8)
    assert (L*F1*R).expand()==s.zeros(8)
    Z=(L*(F2-F1[:,j]*U.inv()*F1[i,:])*R).applyfunc(s.cancel)
    pairs=[([0,3],[2,7]),([1,2],[3,6]),([4,6],[1,4]),([5,7],[0,5])]
    for I,J in pairs:
        assert Z[I,complement(J,8)]==s.zeros(2,6)
        assert Z[I,J].det().expand()==0
        assert {v**2 for v in Z[I,J]}=={h**4,k**4,h**2*k**2}
    print('PASS: all four two by two blocks in the normal degree two part.')


def transverse():
    """Transverse to the singular base. No restrictions beyond the stated units."""
    from verify_double_site_invertible import blocks
    F,E,(A,B,C,D,P,R)=blocks()
    u,v,w,z,m,n,p,r=s.symbols('u v w z m n p r')
    vs=[u,v,w,z,m,n,p,r]
    t=s.Symbol('t')

    def tr(l,j,k):
        return s.Matrix([[l,j],[k,-l]])

    data=[tr(a,0,0),tr(b,u,v),
          tr(c,(-b*w+d*u+p*y+r)/a,(-b*z+d*v+p*x+r)/a),
          tr(d,w,z),s.Matrix([[1,m+p],[m-p,1]]),s.Matrix([[x,n+r],[n-r,y]])]
    sub={key:value for M,Z in zip((A,B,C,D,P,R),data) for key,value in zip(M,Z)}
    q=2*m*r-2*n*p+u*z-v*w
    assert (E.xreplace(sub)-s.diag(q,-q)).expand()==s.zeros(2)
    G=F.xreplace(sub).subs({v:t*v for v in vs}).expand()
    F0,F1,F2=[G.applyfunc(lambda entry:entry.coeff(t,i)) for i in range(3)]
    i,j=complement([0,7,8,15],16),complement([6,7,14,15],16)
    pivot=F0[i,j]
    assert s.factor(pivot.det(method='domain-ge')) in (256*x**4*y**4*delta**4,-256*x**4*y**4*delta**4)
    U=pivot.inv(method='DM').applyfunc(s.factor)
    I=s.eye(16)
    L=I[complement(i,16),:]
    V=(I[:,complement(j,16)]-I[:,j]*U*F0[i,complement(j,16)]).applyfunc(s.cancel)
    assert L*F0==s.zeros(4,16)
    assert (L*F1*V).applyfunc(s.cancel)==s.zeros(4)
    Z=L*F2*V-L*F1[:,j]*U*(F1[i,:]*V)
    f=s.cancel(Z[0,2])
    assert s.cancel(s.diff(f,m,n)-2)==0
    J=s.zeros(4)
    J[:2,2:]=s.eye(2)
    J[2:,:2]=-s.eye(2)
    for entry in Z-J*f:
        assert s.cancel(entry-entry.diff(m,r)*q/2)==0
    K=s.hessian(q,vs).inv()*s.hessian(f,vs).applyfunc(s.cancel)
    assert s.cancel(K.trace()+8)==0
    field=s.QQ.frac_field(a,b,c,d,x,y)
    M=K.to_DM().convert_to(field)
    assert (M*M+M*field(2)).is_zero_matrix
    print('PASS: transverse quadratic Schur term, involution and equal multiplicities.')


if __name__=='__main__':
    diagonal()
    nilpotent()
    vertex()
    transverse()
