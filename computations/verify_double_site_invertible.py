"""Schur complement at L0=I. Universal identities, no evaluation of parameters."""
import sympy as s
from verify_double_site_odd_matrix import system


def bracket(X,Y):
    return X*Y-Y*X


def blocks():
    def tr(name):
        a,b,c=s.symbols(name+'0:3')
        return s.Matrix([[a,b],[c,-a]])
    A,B,C,D=map(tr,'ABCD')
    P=s.Matrix(2,2,s.symbols('p:4'))
    R=s.Matrix(2,2,s.symbols('r:4'))
    M=P*R-bracket(A,C)
    E=bracket(A,C)+bracket(B,D)-P*R+P.T*R.T
    assert E.trace().expand()==0
    L=[s.eye(2),P,M,R.T]
    T=[A.T,B.T,C,D]
    H=system(L,T,check_base=False)[0]
    # Q_j plus its two scalar coordinates in auxiliary group j+1.
    groups=[list(range(6*i,6*i+6))+[24+2*((i+1)%4)+h for h in range(2)]
            for i in range(4)]
    I=sorted(groups[2]+groups[3])
    J=groups[0]+groups[1]
    U=H[16:,I]
    assert not U.free_symbols and abs(U.det())==16
    G=(H[:16,J]-H[:16,I]*U.inv()*H[16:,J]).expand()
    assert all(s.Poly(w,*G.free_symbols).is_homogeneous and
               s.Poly(w,*G.free_symbols).total_degree()==2 for w in G if w)
    F=G[:8,:8]
    assert F.free_symbols<=set(A)|set(C)|set(P)
    det=F.to_DM().det().as_expr()
    assert (det+4*P.det()**4*bracket(A,C).det()**2).expand()==0
    print('PASS: invertible pivot, 16 by 16 homogeneous residual and 8 by 8 determinant over Q.')
    return G,E,(A,B,C,D,P,R)


if __name__=='__main__':
    blocks()
