"""Rank-one residual condition: quadratic spans on a plane and at infinity."""
from itertools import combinations, combinations_with_replacement, product
import numpy as np
import sympy as s
from flint import nmod_mat
from verify_double_site_invertible import blocks


def minor_rank(coefficients,monomials,target):
    prime=1009
    def residue(x):
        return int(x.p)*pow(int(x.q),-1,prime)%prime
    M=np.array([[residue(x) for x in row] for row in coefficients.tolist()],
               dtype=np.int64).reshape(8,8,len(monomials))
    rows=[]
    for i,j in combinations(range(8),2):
        for k,l in combinations(range(8),2):
            rows.append(np.outer(M[i,k],M[j,l])-np.outer(M[i,l],M[j,k]))
    H=np.array(rows).reshape(784,-1)
    groups={}
    for i,(u,v) in enumerate(product(monomials,repeat=2)):
        groups.setdefault(tuple(sorted(u+v)),[]).append(i)
    W=np.array([H[:,idx].sum(axis=1) for idx in groups.values()]).T%prime
    assert W.shape==(784,target[0])
    rank=nmod_mat(W.tolist(),prime).rank()
    assert rank==target[1]
    print('PASS mod 1009:',W.shape,'rank',rank)


def residual(inputs,values):
    F,E,(A,B,C,D,P,R)=inputs
    sub=dict(zip([*A[:3],*C[:3],*P],values))
    F=F.subs(sub)
    S=(F[8:,8:]-F[8:,:8]*F[:8,:8].inv()*F[:8,8:]).expand()
    v=[*B[:3],*D[:3]]
    z=s.Symbol('z')
    w=[*R,z]
    L=s.Matrix(list(S)).jacobian(v)
    assert L.free_symbols<=set(R)
    Q=S.subs(dict.fromkeys(v,0))
    L=L+(z-1)*L.subs(dict.fromkeys(R,0))
    Q=Q.applyfunc(lambda g:s.cancel(z**2*g.subs({r:r/z for r in R})))
    U=s.Matrix.hstack(*[L.diff(r) for r in w])
    return U,L,Q,w,E.subs(sub),B,D


def verify(inputs):
    U,L,Q,w,E,B,D=residual(inputs,[0,2,1,0,1,3,1,3,2,1])
    base=dict(zip(w,[0,5,5,0,1]))
    assert E.subs(base).subs(dict(zip(D[:3],B[:3])))==s.zeros(2)
    assert L.subs(base)*s.eye(3).col_join(s.eye(3))==s.zeros(64,3)
    assert Q.subs(base)==s.zeros(8)
    other=dict(zip(w,[-10,-25,25,10,21]))
    assert L.subs(other)*s.Matrix([-5,2,-2,5,-2,2])==s.zeros(64,1)
    minor_rank(U,[(i,j+5) for i in range(5) for j in range(6)],(315,266))
    X=s.Matrix(s.symbols('x:3'))
    plane=s.Matrix([[1,2,4],[-1,2,1],[5,4,2],[3,-4,7],[2,1,0]])
    assert plane.rank()==3
    proj=dict(zip(w,plane*X))
    H=L.subs(proj)
    K=Q.subs(proj).expand().reshape(64,1)
    pairs=list(combinations_with_replacement(range(3),2))
    W=s.Matrix.hstack(*[H.diff(u) for u in X],
                      *[K.diff(X[i]).diff(X[j])/(1+(i==j)) for i,j in pairs])
    minor_rank(W,[(i,j+3) for i in range(3) for j in range(6)]+pairs,(201,201))


def three_tests(inputs,values):
    U,L,Q,w,_,B,D=residual(inputs,values)
    h=s.eye(5).col_join(s.Matrix([[2,4,5,2,-1]]))
    assert h.row_join(s.eye(3).col_join(s.eye(3))).rank()==6
    minor_rank(U*s.diag(*([h]*5)),[(i,j+5) for i in range(5) for j in range(5)],(225,204))
    plane=s.Matrix([[1,2,4],[-1,2,1],[5,4,2],[3,-4,7],[2,1,0]])
    minor_rank(U*s.kronecker_product(plane,s.eye(6)),
               [(i,j+3) for i in range(3) for j in range(6)],(126,126))
    X=s.Matrix(s.symbols('x:2'))
    proj=dict(zip(w,plane[:,:2]*X))
    H=L.subs(proj)
    K=Q.subs(proj).expand().reshape(64,1)
    pairs=list(combinations_with_replacement(range(2),2))
    W=s.Matrix.hstack(*[H.diff(u) for u in X],
                      *[K.diff(X[i]).diff(X[j])/(1+(i==j)) for i,j in pairs])
    minor_rank(W,[(i,j+2) for i in range(2) for j in range(6)]+pairs,(92,92))


if __name__=='__main__':
    inputs=blocks()
    verify(inputs)
    samples=[[1,2,3,3,4,1,1,0,0,1],[0,1,0,3,4,1,2,1,7,3],
             [1,2,3,0,0,1,2,1,7,3],[1,2,3,3,4,1,1,3,-1,1]]
    A,_,C,_,P,_=inputs[2]
    for i,values in enumerate(samples):
        sub=dict(zip([*A[:3],*C[:3],*P],values))
        X,Y,Z=[g.subs(sub) for g in [A,C,P]]
        assert Z.det() and (X*Y-Y*X).det()
        assert [Z==Z.T,X.det()==0,Y.det()==0,(Z+Z.T).det()==0][i]
        three_tests(inputs,values)
