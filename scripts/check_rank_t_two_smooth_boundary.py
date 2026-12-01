#!/usr/bin/env python3
"""Exact certificate for a smooth 12-dimensional fixed-F non-Frobenius germ.

2026-12-02 / v1. The smoothness argument is in research/notes/finite_edge_completion_search.tex.
This checks a rational family, its rank-12 differential, and the rank-60
Jacobian of all 81 equations in all 72 fixed-F variables. It is not a
classification of all fixed-F completions, nor an AS assertion.
"""
import sympy as s
from check_general_rank_t_two import F, SL3, commutator, zero, residuals
from check_finite_edge_completion_moment import companion_operator, INDEX
from check_marked_completion_frobenius import traceless_centralizer_dimension

e1,e2,e3=(s.eye(3)[:,i] for i in range(3))
N=F[1]


def triangular(x,y,a,b):
    return s.diag((x+y)/3,(y-2*x)/3,(x-2*y)/3)+a*e1*e2.T+b*e1*e3.T


def family(h,k,lam,mu,B1,B2):
    H=h*N+k*N**2
    u=e1+lam*e3
    w=mu*e1+e3
    S=s.Matrix.hstack(e2,u,w)
    Sinv=S.inv()
    inputs=(F[0]+lam*F[2],mu*F[0]+F[2])
    L=[-commutator(H,A) for A in inputs]
    columns=((1,2),(0,1))
    C=[L[i][:,columns[i]] for i in range(2)]
    R=[C[i][:2,:].inv()*L[i][:2,:] for i in range(2)]
    assert all(zero(Li-Ci*Ri) for Li,Ci,Ri in zip(L,C,R))
    Bs=(B1,B2)
    W=[Ci*Bi for Ci,Bi in zip(C,Bs)]
    V=[Bi.inv()*Ri for Bi,Ri in zip(Bs,R)]
    x,a=W[0][:,0],W[0][:,1]
    y,b=W[1][:,0],W[1][:,1]
    gamma,p=V[0][0,:].T,-V[0][1,:].T
    delta,q=V[1][0,:].T,-V[1][1,:].T
    Q0=[triangular(x[i],y[i],a[i],b[i]) for i in range(3)]
    P0=[triangular(p[i],q[i],gamma[i],delta[i]) for i in range(3)]
    Q=tuple(S*A*Sinv for A in Q0)
    P=tuple(S*A*Sinv for A in P0)
    G=(s.zeros(3),H,s.zeros(3))
    data=dict(H=H,S=S,Sinv=Sinv,inputs=inputs,L=L,C=C,R=R,Bs=Bs,W=W,V=V,Q0=Q0,P0=P0)
    return G,Q,P,data


def differential(data,dh=0,dk=0,dlam=0,dmu=0,dB1=None,dB2=None):
    dB1=s.zeros(2) if dB1 is None else dB1
    dB2=s.zeros(2) if dB2 is None else dB2
    dBs=(dB1,dB2)
    H,S,Sinv=(data[t] for t in ('H','S','Sinv'))
    dH=dh*N+dk*N**2
    dS=s.Matrix.hstack(s.zeros(3,1),dlam*e3,dmu*e1)
    dinputs=(dlam*F[2],dmu*F[0])
    dL=[-commutator(dH,A)-commutator(H,dA) for A,dA in zip(data['inputs'],dinputs)]
    columns=((1,2),(0,1))
    dC=[dL[i][:,columns[i]] for i in range(2)]
    dR=[data['C'][i][:2,:].inv()*(dL[i][:2,:]-dC[i][:2,:]*data['R'][i]) for i in range(2)]
    dW=[dCi*Bi+Ci*dBi for dCi,Bi,Ci,dBi in zip(dC,data['Bs'],data['C'],dBs)]
    dV=[Bi.inv()*(dRi-dBi*Vi) for Bi,dRi,dBi,Vi in zip(data['Bs'],dR,dBs,data['V'])]
    dx,da=dW[0][:,0],dW[0][:,1]
    dy,db=dW[1][:,0],dW[1][:,1]
    dgamma,dp=dV[0][0,:].T,-dV[0][1,:].T
    ddelta,dq=dV[1][0,:].T,-dV[1][1,:].T
    dQ0=[triangular(dx[i],dy[i],da[i],db[i]) for i in range(3)]
    dP0=[triangular(dp[i],dq[i],dgamma[i],ddelta[i]) for i in range(3)]
    def conjugate_derivative(A,dA):
        return dS*A*Sinv+S*dA*Sinv-S*A*Sinv*dS*Sinv
    dQ=tuple(conjugate_derivative(A,dA) for A,dA in zip(data['Q0'],dQ0))
    dP=tuple(conjugate_derivative(A,dA) for A,dA in zip(data['P0'],dP0))
    dG=(s.zeros(3),dH,s.zeros(3))
    return dG,dQ,dP


def coordinates(triples):
    # SL3 order is E12,E13,E21,E23,E31,E32,H1,H2.
    return s.Matrix([value for triple in triples for A in triple
                     for value in (A[0,1],A[0,2],A[1,0],A[1,2],A[2,0],A[2,1],A[0,0],-A[2,2])])


def main():
    x,y,a,b,p,q,g,d=s.symbols('x y a b p q g d')
    assert zero(commutator(triangular(x,y,a,b),triangular(p,q,g,d))
                -(x*g-a*p)*e1*e2.T-(y*d-b*q)*e1*e3.T)
    h,k,lam,mu=s.symbols('h k lam mu')
    H=h*N+k*N**2
    assert (-commutator(H,F[0]+lam*F[2])).det()==0
    assert (-commutator(H,mu*F[0]+F[2])).det()==0
    print('PASS: generic triangular commutator identity and two rank-at-most-two pencils.')

    X=s.Matrix([[1,0,1],[-4,-1,0],[0,0,0]])
    Y=s.Matrix([[0,0,0],[-1,0,1],[0,0,0]])
    Z=s.Matrix([[-s.Rational(1,3),0,-1],[0,-s.Rational(1,3),4],[0,0,s.Rational(2,3)]])
    Pstar=(-Z,-Y,X)
    Qstar=(X,Y,Z)
    Sstar=s.Matrix.hstack(e2,e1,-e1+e3)
    Qt=[Sstar.inv()*A*Sstar for A in Qstar]
    xs=s.Matrix([A[0,0]-A[1,1] for A in Qt]);aa=s.Matrix([A[0,1] for A in Qt])
    ys=s.Matrix([A[0,0]-A[2,2] for A in Qt]);bb=s.Matrix([A[0,2] for A in Qt])
    L1=-commutator(2*N,F[0]);L2=-commutator(2*N,-F[0]+F[2])
    B1=L1[:2,(1,2)].inv()*s.Matrix.hstack(xs,aa)[:2,:]
    B2=L2[:2,(0,1)].inv()*s.Matrix.hstack(ys,bb)[:2,:]
    assert B1.det()!=0 and B2.det()!=0
    G,Q,P,data=family(s.Integer(2),s.Integer(0),s.Integer(0),-s.Integer(1),B1,B2)
    assert Q==Qstar and P==Pstar and zero(residuals(G,Q,P))
    assert all(s.trace(A)==0 for triple in (G,Q,P) for A in triple)
    assert s.Matrix.hstack(e3,X*e3,Y*e3).det()==1
    assert [traceless_centralizer_dimension(T) for T in (G,F,Q,P)]==[2,0,0,0]
    print('PASS: exact rank(T)=2 basepoint; c=(2,0,0,0); B1=',B1,'B2=',B2)

    directions=[dict(dh=1),dict(dk=1),dict(dlam=1),dict(dmu=1)]
    for side in ('dB1','dB2'):
        for i in range(2):
            for j in range(2):
                E=s.zeros(2);E[i,j]=1;directions.append({side:E})
    D=s.Matrix.hstack(*(coordinates(differential(data,**direction)) for direction in directions))
    assert D.shape==(72,12) and D.rank()==12
    A=companion_operator(F,Q)
    columns=[]
    for slot in range(3):
        for H in SL3:
            brackets=[commutator(H,Pd) for Pd in P]
            columns.append(s.Matrix([brackets[d][a,c] if b==slot else 0 for a,b,c,d in INDEX]))
    J=A[:,:24].row_join(s.Matrix.hstack(*columns)).row_join(A[:,24:])
    assert J.shape==(81,72) and J.rank()==60 and zero(J*D)
    print('PASS: rational family differential rank 12; full fixed-F Jacobian rank 60; J D=0.')
    # One independent rational point checks indexing away from the basepoint.
    G,Q,P,_=family(s.Integer(3),s.Integer(1),s.Rational(1,2),-s.Integer(2),
                   s.Matrix([[1,2],[0,1]]),s.Matrix([[2,1],[1,1]]))
    assert zero(residuals(G,Q,P))
    print('PASS: independent exact point of the rational family. Smoothness and exclusion use the proof.')


if __name__=='__main__':
    main()
