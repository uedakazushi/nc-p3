#!/usr/bin/env python3
"""2026-12-02 / v2. Exact identities for the full equal-plane branch W=<e1,e3>.

This checks the universal equations in the hand proof.  The branch is
X13 != 0, X23=0, Y=tX+R_z with phi=e2^t, z!=0; both X21 charts.
It is not an exclusion of all rank-Z-one inputs.
"""
import sympy as sp
from check_finite_edge_completion_moment import SL3,commutator,unit
from check_fixed_edge_reconstruction import reconstruct


def zero(M):return M.applyfunc(sp.expand)==sp.zeros(*M.shape)


def main():
    x11,x12,k,x,x22,x31,x32=sp.symbols('x11 x12 k x x22 x31 x32')
    X=sp.Matrix([[x11,x12,k],[x,x22,0],[x31,x32,-x11-x22]])
    phi=sp.Matrix([[0,1,0]]);e1,e2,v=(sp.eye(3)[:,i]for i in range(3))
    z=sp.Matrix(sp.symbols('z0:3'));a=sp.Matrix(sp.symbols('a0:3'));b=sp.Matrix(sp.symbols('b0:3'))
    def R(u):return u*phi-(phi*u)[0]*sp.eye(3)/3
    t,lam,mu,m=sp.symbols('t lam mu m')
    Y=t*X+R(z);P2=lam*X+R(a);P3=mu*X+R(b)
    assert zero(commutator(Y,P2)*e1-x*(lam*z-t*a))
    assert sp.det(sp.Matrix.hstack(v,X*v,X**2*v))==k*k*x
    assert sp.factor(sp.Matrix.vstack(phi,phi*X,phi*X**2).det())==-k*x*x
    # In the normalized P2=-Y chart, show the identities used to eliminate
    # b and to identify the rank-one image of [X,A].
    A=sp.Matrix(3,3,sp.symbols('q0:9'))
    B=commutator(X,A);p=A[1,0];q=A[1,2]
    T23=commutator(Y,P3)
    assert zero(commutator(R(z),A)*e1-p*z)
    assert zero(commutator(R(z),A)*v-q*z)
    assert zero(T23*e1-(-t*x*b+mu*x*z))
    assert zero(commutator(X,P3)*v)
    assert zero(commutator(X,P3)*e1+x*b)
    assert zero(commutator(X,P3)*e2-commutator(X,-Y)*e1+T23*e1-((X-(X[1,1]+t*x)*sp.eye(3))*b-x*(1-mu)*z))
    # Rank-one image plus trace zero annihilates its own image vector.
    rank_one=z*(p*phi-x*m*sp.Matrix([[0,0,1]])/2)
    assert zero(rank_one*z-sp.trace(rank_one)*z)
    # The non-eigenvector branch forces P3=X and [X,A]=0.  The explicit
    # polynomial A is fixed by A21=0, A23=x and trace zero.
    A=(X**2+X[2,2]*X-sp.trace(X**2)*sp.eye(3)/3)/k
    assert zero(commutator(X,A)) and sp.expand(A[1,0])==0 and sp.expand(A[1,2])==x
    assert sp.expand(sp.trace(A))==0
    P=(A,-Y,X)
    T=[[commutator(Q,H)for H in P]for Q in(X,Y)]
    G=reconstruct(T);C=commutator(X,Y)
    g=lambda i,j:sp.Matrix([H[i,j]for H in G])
    assert zero(g(0,2)) and zero(g(2,1))
    assert zero(g(0,0)-C*e2) and zero(g(2,2)+C*e2)
    U=sp.Matrix(3,3,sp.symbols('u0:9'));UX=commutator(U,X)
    assert zero(commutator(U,A)-(UX*X+X*UX+X[2,2]*UX)/k)
    assert zero(C*e2-(X*z-X[1,1]*z))
    # At t=0, Y acts by a scalar on W, and e2*F_xi=0 for xi in W.
    xi1,xi3=sp.symbols('xi1 xi3');xi=sp.Matrix([xi1,0,xi3])
    Fxi=xi1*sp.diag(-1,0,1)+xi3*unit(2,0)
    assert phi*Fxi==sp.zeros(1,3)
    assert zero(R(z)*xi+(phi*z)[0]*xi/3)
    assert sp.Matrix([[1,0,0]])*Fxi==sp.Matrix([[-xi1,0,0]])
    # Noncyclic chart x=0: X,Y,P3 preserve W; their commutators with P3
    # vanish on W, and the difference of the two P1 column commutators is
    # exactly z * phi*P1*v.  Since z!=0 this forces P1*v into W.
    X0=X.subs(x,0);Y0=Y.subs(x,0);P30=P3.subs(x,0)
    assert phi*X0==X0[1,1]*phi
    assert zero(commutator(X0,P30)*e1) and zero(commutator(Y0,P30)*e1)
    AA=sp.Matrix(3,3,sp.symbols('aa0:9'))
    assert zero((commutator(Y0,AA)-t*commutator(X0,AA))*v-z*(phi*AA*v)[0])
    print('PASS universal 18-condition reductions, cyclic determinants k^2*x and -k*x^2, and the rank-one-image trace identity.')
    print('PASS explicit polynomial P1, reconstructed G and last-row implications; noncyclic x=0 invariance and both zero-projection line obstructions.')
    print('The four-edge exclusion uses the hand proof, the P-dependence obstruction, and geometric irreducibility; no AS existence claim.')


if __name__=='__main__':main()
