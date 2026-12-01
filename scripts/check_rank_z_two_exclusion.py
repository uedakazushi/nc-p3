#!/usr/bin/env python3
"""2026-12-02 / v1. Universal polynomial checks for the common-row obstruction.

Run from nc-p3 root. This verifies exact implications of the original residual
on 3-by-3 symbolic matrices; the invariant-plane proof is in the TeX note.
No formal proof or claim of a finite-edge Frobenius example is made.
"""
import sympy as sp
from check_finite_edge_completion_moment import SL3,commutator,INDEX
from check_finite_edge_completion_search import fixed_input
from check_fixed_edge_reconstruction import reconstruct
from check_marked_completion_frobenius import traceless_centralizer_dimension


def zero(M):
    return M.applyfunc(sp.expand)==sp.zeros(*M.shape)


def main():
    X=sp.Matrix(3,3,sp.symbols('x0:9'))
    Y=sp.Matrix(3,3,sp.symbols('y0:9'))
    U=sp.Matrix(3,3,sp.symbols('z0:9'))
    a=sp.Matrix(sp.symbols('a0:3'));b=sp.Matrix(sp.symbols('b0:3'))
    r,s=sp.symbols('r s');phi=sp.Matrix([[r,s,0]])
    e1,e2,v=(sp.eye(3)[:,i]for i in range(3))
    P2=a*phi-(phi*a)[0]*sp.eye(3)/3
    P3=b*phi-(phi*b)[0]*sp.eye(3)/3
    T12=commutator(X,P2);T13=commutator(X,P3)
    T22=commutator(Y,P2);T23=commutator(Y,P3)
    T32=commutator(U,P2);T33=commutator(U,P3)
    nu=(phi*X*e1)[0];lam=(phi*Y*e1)[0]
    mu=(phi*X*e2)[0]+lam
    theta=(phi*U*v)[0];lam3=(phi*U*e1)[0];eta3=(phi*U*e2)[0]
    # Original b=3 residuals after the already-verified reconstruction.
    g12=-T12*e1;g13=-T13*e1/2
    g32=sp.Matrix(sp.symbols('g0:3'))
    residual_R2=-g12+T32*v
    residual_R3=-g13+T33*v
    residual_D2=-g32+T32*e1
    residual_D3=T33*e1
    residual_N3=g32+T33*e2
    assert zero(residual_R2-(r*X*a-(nu+theta)*a))
    assert zero(2*residual_R3-(r*X*b-(nu+2*theta)*b))
    assert zero(T22*e1-(r*Y*a-lam*a))
    assert zero(T13*e2-T12*e1+T23*e1-(r*Y*b+s*X*b-mu*b-r*X*a+nu*a))
    assert zero(residual_D3-(r*U*b-lam3*b))
    assert zero(residual_D2+residual_N3-(r*U*a+s*U*b-lam3*a-eta3*b))
    assert zero(T12*v+a*(phi*X*v)[0])
    assert zero(T22*v+a*(phi*Y*v)[0])
    # Check the displayed scalar-plane map is injective on concrete nonzero
    # phi charts; its general injectivity follows from the rank-one proof.
    for rr,ss in ((1,0),(0,1),(1,1)):
        Q=P2.subs({r:rr,s:ss})
        M=sp.Matrix([[sp.diff(Q[i,j],aa)for aa in a]for i in range(3)for j in range(3)])
        assert M.rank()==3
    print('PASS all eight universal polynomial identities from the original b=3 residuals and first-two-row equations.')
    print('Common-row invariant-plane consequence is established by the accompanying proof in both r charts.')
    print('Four-edge finite exclusion also uses the separate P-linear-dependence lemma and geometric irreducibility theorem.')


def check_partial_invariance_obstruction():
    X=sp.Matrix([[0,0,1],[-1,0,0],[1,0,0]])
    Y=sp.Matrix([[0,-1,1],[0,0,0],[0,1,0]])
    P1=sp.Matrix([[2,0,-3],[0,-1,-3],[-3,-3,-1]])/6
    P2=sp.Matrix([[-1,0,0],[0,2,0],[0,-3,-1]])/3
    P3=sp.Matrix([[-1,-3,0],[0,2,0],[0,0,-1]])/3
    P=(P1,P2,P3);F=fixed_input()
    v=sp.eye(3)[:,2];phi=sp.Matrix([[0,1,0]])
    assert X*v==Y*v==sp.eye(3)[:,0] and (Y-X).rank()==2
    assert (phi*P1*v)[0]==-sp.Rational(1,2)
    G=reconstruct([[commutator(Q,H)for H in P]for Q in(X,Y)])
    q=sp.symbols('q0:8');U=sum((q[i]*SL3[i]for i in range(8)),sp.zeros(3));Q=(X,Y,U)
    residual=[sp.expand(commutator(G[a],F[c])[b,d]+commutator(Q[b],P[d])[a,c])for a,b,c,d in INDEX]
    assert all(z==0 for z,ind in zip(residual,INDEX)if ind[1]<2)
    assert traceless_centralizer_dimension(P)==traceless_centralizer_dimension(G)==0
    assert residual[INDEX.index((0,2,0,1))]==sp.Rational(5,2)
    assert X.det()==0 and Y[1,0]==0
    print('PASS exact rank-Z-two counterexample to P1(W)<=W from the first 54 equations; C_P=C_G=0.')
    print('PASS original residual (1,3,1,2)=5/2 for every trace-zero Q3: no full completion exists.')


if __name__=='__main__':
    main()
    check_partial_invariance_obstruction()
