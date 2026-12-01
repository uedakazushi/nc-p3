#!/usr/bin/env python3
"""2026-12-02 / v1. Exact rank-Z-one plane-exchange and transverse-frame controls.

Run python scripts/check_rank_z_one_duality.py from the repository root. This does not solve the remaining
completion equations or claim a finite/Frobenius/AS example.
"""
import sympy as s
from check_finite_edge_completion_moment import commutator

e1,e2,v=(s.eye(3)[:,i] for i in range(3))


def zero(A):
    return all(s.expand(x)==0 for x in A)


def rank_one_part(z,phi):
    return z*phi-(phi*z)[0]*s.eye(3)/3


def check_pair(Q,P):
    assert all(zero(commutator(A,B)*v) for A in Q for B in P)
    assert all(s.trace(A)==0 for A in (*Q,*P))
    assert s.Matrix.hstack(*(s.Matrix(A).reshape(9,1) for A in P)).rank()==2
    qi=next(i for i in range(2) if s.Matrix.hstack(v,Q[i]*v).rank()==2)
    pi=next(i for i in range(2) if s.Matrix.hstack(v,P[i]*v).rank()==2)
    X,Y=Q[qi],Q[1-qi]
    H,J=P[pi],P[1-pi]
    ab=s.Matrix.hstack(X*v,v).gauss_jordan_solve(Y*v)[0]
    gd=s.Matrix.hstack(H*v,v).gauss_jordan_solve(J*v)[0]
    Z=Y-ab[0]*X-ab[1]*s.eye(3)
    ZP=J-gd[0]*H-gd[1]*s.eye(3)
    assert Z.rank()==ZP.rank()==1
    assert zero(Z*s.Matrix.hstack(v,P[0]*v,P[1]*v))
    assert zero(ZP*s.Matrix.hstack(v,Q[0]*v,Q[1]*v))
    assert s.Matrix.hstack(v,P[0]*v,P[1]*v).rank()==2
    assert s.Matrix.hstack(v,Q[0]*v,Q[1]*v).rank()==2
    return s.Matrix.hstack(v,X*v,H*v).det()


def main():
    a,b,c,d,e,f,g,alpha,gamma=s.symbols('a b c d e f g alpha gamma')
    z=s.Matrix(s.symbols('z0:3'));t=s.Matrix(s.symbols('t0:3'))
    X=s.Matrix([[0,a,b],[1,c,d],[0,e,-c]])
    H=s.Matrix([[0,b,f],[0,d,g],[1,-c,-d]])
    Y=alpha*X+rank_one_part(z,e2.T)
    J=gamma*H+rank_one_part(t,v.T)
    # In the moving frame, the distinguished vector is e1.
    assert all(zero(commutator(A,B)*e1) for A in (X,Y) for B in (H,J))
    assert all(s.trace(A)==0 for A in (X,Y,H,J))
    print('PASS symbolic seven-coefficient frame: all four column-commutator identities.')

    spec={a:1,b:2,c:3,d:4,e:5,f:6,g:7,alpha:2,gamma:3,
          **dict(zip(z,(1,2,3))),**dict(zip(t,(4,5,6)))}
    S=s.Matrix.hstack(v,s.Matrix([2,3,4]),s.Matrix([5,7,11]))
    assert S.det()!=0
    XX,YY,HH,JJ=[S*A.subs(spec)*S.inv() for A in (X,Y,H,J)]
    for Q in ((XX,YY),(YY,XX)):
        for P in ((HH,JJ),(JJ,HH)):
            assert check_pair(Q,P)!=0
    # Force the secondary vectors to be scalar multiples of v, so the
    # reconstruction must also handle both index-selection boundaries.
    spec0={**spec,alpha:0,gamma:0}
    XX,YY,HH,JJ=[S*A.subs(spec0)*S.inv() for A in (X,Y,H,J)]
    assert check_pair((YY,XX),(JJ,HH))!=0
    print('PASS rational W!=K plane exchange, both Q/P index choices and their scalar-vector boundaries.')

    X=s.Matrix([[1,2,3],[4,5,6],[7,8,-6]])
    w=X*v
    phi=s.Matrix([v.cross(w)]).T
    Y=2*X+rank_one_part(s.Matrix([1,2,3]),phi)
    H=3*X+rank_one_part(s.Matrix([4,5,6]),phi)
    J=5*X+rank_one_part(s.Matrix([2,7,1]),phi)
    assert check_pair((X,Y),(H,J))==0
    print('PASS rational W=K control: the same kernel-plane exchange holds.')

    A=s.Matrix(3,3,s.symbols('A0:9'))
    B=s.Matrix(3,3,s.symbols('B0:9'))
    C=commutator(A,B)
    assert s.expand(s.trace(A*B*C)-s.trace(C*C)/2)==0
    assert all(s.expand(s.trace(A**i*C))==0 and s.expand(s.trace(B**i*C))==0 for i in range(3))
    # Nonzero rank-one cyclic-pair control for the final structural lemma.
    A=s.diag(0,1,2)
    B=s.Matrix([[0,1,1],[0,2,0],[0,0,3]])
    vv=s.Matrix([1,1,-s.Rational(1,2)])
    C=commutator(A,B)
    assert C.rank()==1 and zero(C*vv)
    assert s.Matrix.hstack(vv,A*vv,B*vv).det()!=0
    uu=C.columnspace()[0]
    assert s.Matrix.hstack(uu,A*uu,B*uu).rank()==1
    print('PASS trace identities and a cyclic-pair rank-one-commutator control; general proof is in the note.')


if __name__=='__main__':
    main()
