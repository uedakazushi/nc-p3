"""Uniform lower ranks for shared normal kernels. Only constants and r pivot."""
import sympy as s
from verify_double_site_odd_matrix import system

x,y,z,r,t,a,b,c,f,j=s.symbols('x y z r t a b c f j')
v,e=s.eye(2)[:,0],s.eye(2)[:,1]
g=f+t*x


def inputs(i):
    m=v if i==1 else e
    S=s.Matrix([[x,y],[z,-x]])
    T2=t*(v*m.T-s.eye(2)*m.dot(v)/2)
    U=s.Matrix([[a,g],[b,t*z]])
    W=s.Matrix([[a,g],[c,t*y]]) if i==1 else s.Matrix([[b,t*z],[c,f-t*x]])
    L=[e*v.T,U,W.T,m*e.T]
    T=[S.T,s.Matrix([[0,1],[j,0]]),T2,r*s.Matrix([[0,j],[1,0]])]
    return L,T,U,W


def reduce_pivots(M,unit):
    while True:
        def eligible(h):
            return h!=0 and (h/unit).is_number
        weights=[sum(1 for h in M.row(i) if h) for i in range(M.rows)]
        sizes=[sum(1 for h in M.col(k) if h) for k in range(M.cols)]
        choices=[(weights[i]*sizes[k],i,k) for i in range(M.rows)
                 for k in range(M.cols) if eligible(M[i,k])]
        if not choices:
            return M
        _,i,k=min(choices)
        I=[u for u in range(M.rows) if u!=i]
        J=[u for u in range(M.cols) if u!=k]
        M=(M[I,J]-M[I,k]*M[i,J]/M[i,k]).expand()


def check(M,N):
    assert M.shape==N.shape
    assert all(s.cancel(u)==0 for u in M-N),(M,N)


def verify(i):
    L,T,U,W=inputs(i)
    H=system(L,T)[0]
    assert H.subs({x:1,y:2,z:3,r:2,t:1,a:1,b:2,c:3,f:1,j:2}).rank()==28
    A=reduce_pivots(H,s.Integer(1))
    assert A.shape==(16,16)
    M=reduce_pivots(A,r)
    assert M.shape==(12,12)
    if i==1:
        p,q=s.Matrix([-y,z]),s.Matrix([-c,b])
        I,J=[10,11],[1,2,4,5]
        R,k=[1,4,3,6],2
    else:
        p,q=s.Matrix([-z,x]),s.Matrix([-b,(a-c)/2])
        I,J=[8,9],[0,1,3,4]
        R,k=[0,1,2,3],6
    D=(j*t*p.T).row_join(q.T).col_join(q.T.row_join(t*p.T))
    check(M[I,J],D*i)
    check(M[I,[u for u in range(12) if u not in J]],s.zeros(2,8))
    # Two independent columns if p is nonzero. Otherwise use q twice.
    check(M[R,[6,7]],s.diag(2*p if i==1 else s.Matrix([-z,2*x]),
                              2*p if i==1 else s.Matrix([-z,2*x])))
    check(M[R[:2],[11]],-q if i==1 else s.Matrix([b,c-a]))
    check(M[R[2:],[8]],-q if i==1 else s.Matrix([b,c-a]))
    check(M[R[2:],[11]],-t*p if i==1 else s.Matrix([t*z,-2*t*x]))
    check(M[[k],[6,7]],s.zeros(1,2))
    extra=s.Matrix([[2*b*x+(c-a)*z,0,0,0]]) if i==2 else s.zeros(1,4)
    check(M[[k],J],extra+(-i)*((a*p.T).row_join(g*p.T)))

    w=s.Symbol("w")
    case={j:w**2,a:w*g,b:w*t*z,c:w*t*y if i==1 else w*(f-t*x)}
    check((q-w*t*p).subs(case),s.zeros(2,1))
    check(extra.subs(case),s.zeros(1,4))
    line=v-w*e
    for op in [U,W,T[1]+w*s.eye(2),T[3].T+r*w*s.eye(2)]:
        check((op*line).subs(case),s.zeros(2,1))

    B=reduce_pivots(H.subs(r,0),s.Integer(1))
    assert B.shape==(16,16)
    C=[6,14,7,15,9,10]
    check(B[8:,C],s.zeros(8,6))
    check(B[12:,[0,1,2,12]],s.Matrix([[a,0,b,a],[g,0,t*z,g],
                                      [-b,a,0,b],[-t*z,g,0,t*z]]))
    tail=[4,5] if i==1 else [3,4]
    check(B[12:,tail],s.zeros(4,2))
    check(B[[8,9],tail],(t*p).T.col_join(q.T) if i==1 else
          s.Matrix([[-2*b,a-c],[-2*t*z,2*t*x]]))
    rows=[0,1,4,5]
    check(B[rows,C[:4]],s.diag(W[:,1].row_join(2*W[:,0]),W[:,1].row_join(2*W[:,0])))
    J=[3,6] if i==1 else [2,3]
    check(B[J,C[:4]],s.zeros(2,4))
    check(B[J,C[4:]],(2*p).row_join(-q) if i==1 else s.Matrix([[-z,b],[2*x,c-a]]))
    # Additional columns on the top eight rows and the two bottom rows.
    check(B[8:,[8,11]],s.zeros(8,2))
    check(B[rows,[8,9,11]],s.Matrix([
        [0,0,-2*a],[-2*y,0,-c],[2*z,0,-b],[0,0,0]]) if i==1 else
        s.Matrix([[-z,0,-b],[2*x,0,-a-c],[0,0,0],[z,0,-b]]))
    check(B[J,[8,11]],s.zeros(2,1).row_join(-i*t*B[J,9]/2))
    def lift(col):
        return s.Matrix([col[0],col[1],0,col[0]]).T
    pair=lift(W*v).col_join(j*lift(W*e))
    check(B[[8,9],[0,1,2,12]],-pair if i==1 else -pair[[1,0],:])
    # On the common kernel chart d=(w,1), the tail terms cancel.
    same={a:w*g,b:w*t*z,c:w*t*y if i==1 else w*(f-t*x)}
    check((q-w*t*p).subs(same),s.zeros(2,1))
    print('PASS: type',i,'over Q, both branches and all selected blocks.')


if __name__=='__main__':
    verify(1)
    verify(2)
