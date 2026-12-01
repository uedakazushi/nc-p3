#!/usr/bin/env python3
"""2026-12-02 / v1. Universal equal-plane necessary operator, including t=0.

Verifies exact identities and all zero-multiplier rank profiles.  This solves
only the P2 column conditions and T22 e1, not the whole completion system.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as sp
from check_finite_edge_completion_moment import SL3,commutator,unit


def zero(M):return M.applyfunc(sp.expand)==sp.zeros(*M.shape)


def operators(X,zeta,phi,t):
    r=phi[0,0];e1=sp.eye(3)[:,0]
    R=lambda a:a*phi-(phi*a)[0]*sp.eye(3)/3
    Y=t*X+R(zeta)
    L=r*X-(phi*X*e1)[0]*sp.eye(3)
    B=r*Y-(phi*Y*e1)[0]*sp.eye(3)
    return Y,L,B,(-L*zeta).row_join(B)



def physical_operator(q1,q2):
    v=sp.eye(3)[:,2];e1=sp.eye(3)[:,0]
    return sp.Matrix.hstack(*[
        (commutator(q1,h)*v).col_join(commutator(q2,h)*v).col_join(commutator(q2,h)*e1)
        for h in SL3])


def parameter_matrix(x,phi):
    R=lambda a:a*phi-(phi*a)[0]*sp.eye(3)/3
    return sp.Matrix.hstack(x.reshape(9,1), *[
        R(sp.eye(3)[:,j]).reshape(9,1) for j in range(3)])


def main():
    r,s,t,lam=sp.symbols('r s t lam')
    x11,x12,x21,x22,x31,x32=sp.symbols('x11 x12 x21 x22 x31 x32')
    X=sp.Matrix([[x11,x12,s],[x21,x22,-r],[x31,x32,-x11-x22]])
    phi=sp.Matrix([[r,s,0]]);v=sp.eye(3)[:,2];e1=sp.eye(3)[:,0]
    zeta=sp.Matrix(sp.symbols('z0:3'));a=sp.Matrix(sp.symbols('a0:3'))
    R=lambda a:a*phi-(phi*a)[0]*sp.eye(3)/3
    Y,L,B,M=operators(X,zeta,phi,t);P2=lam*X+R(a)
    assert (phi*X*v)[0]==0
    assert zero(commutator(Y,P2)*e1-B*a+lam*L*zeta)
    assert zero(B*zeta-t*L*zeta)
    assert zero(t*commutator(Y,P2)*e1-B*(t*a-lam*zeta))
    assert zero(M*sp.Matrix([t,*zeta]))
    assert zero(commutator(X,P2)*e1-L*a)
    # For t!=0, c is a B-eigenvector with eigenvalue zero; the formula below
    # shows that its line is also preserved by P2, modulo B*c=0.
    c=sp.Matrix(sp.symbols('c0:3'));eta=(phi*Y*e1)[0]
    p2c=(lam*Y+R(c))*c
    assert zero(r*p2c-(lam*eta+sp.Rational(2,3)*r*(phi*c)[0])*c-lam*B*c)
    alpha=(phi*zeta)[0];B0=B.subs(t,0)
    assert zero(B0-r*(zeta*phi-alpha*sp.eye(3)))
    assert zero(phi*B0) and zero(B0*zeta)
    assert zero(B0**2+r*alpha*B0)
    # The rank and kernel arguments for t=0 use only these matrix identities.
    # Check all four resulting ranks at simple rational inputs, including
    # both kappa=0 and kappa!=0 in the last branch.
    phi0=sp.Matrix([[1,0,0]])
    N=unit(0,1)+unit(1,2);D=sp.diag(-1,0,1);E=unit(2,0)
    Xg=D+N+E
    examples=[
        ('alpha nonzero delta nonzero',Xg,sp.Matrix([1,-1,0]),3),
        ('alpha nonzero delta zero',N,sp.Matrix([1,0,0]),2),
        ('alpha zero u independent',Xg,sp.Matrix([0,1,0]),2),
        ('alpha zero u proportional',sp.Matrix([[0,0,0],[0,1,1],[0,0,-1]]),sp.Matrix([0,1,0]),1),
        ('alpha zero u zero',sp.Matrix([[0,0,0],[0,0,1],[0,0,0]]),sp.Matrix([0,1,0]),1),
    ]
    for name,XX,zz,rank in examples:
        YY,LL,BB,MM=operators(XX,zz,phi0,sp.Integer(0))
        assert MM.rank()==rank
        full=physical_operator(XX,YY)
        J=parameter_matrix(XX,phi0)
        assert J.rank()==4 and 8-full.rank()==4-rank
        images=[]
        for j in range(4):
            H=J[:,j].reshape(3,3)
            images.append((commutator(XX,H)*v).col_join(commutator(YY,H)*v).col_join(commutator(YY,H)*e1))
        assert sp.Matrix.hstack(*images)==sp.zeros(6,4).col_join(MM)
        print('PASS t=0 profile:',name,'rank(M)=',rank)
    # The second chart's invertible open set is nonempty.
    LL=Xg-Xg[0,0]*sp.eye(3)
    assert LL.det()==1
    zeta0=sp.Matrix([1,0,0]);q1=zeta0*phi0-sp.eye(3)/3
    for XX,lr in [(Xg,3),(N,2),(unit(1,2),1)]:
        LL=XX-(phi0*XX*e1)[0]*sp.eye(3)
        assert LL.rank()==lr and parameter_matrix(XX,phi0).rank()==4
        assert 8-physical_operator(q1,XX).rank()==4-lr
    # The operator identities themselves hold without imposing phi*X*v=0.
    general=sum((c*H for c,H in zip(sp.symbols('g0:8'),SL3)),sp.zeros(3))
    Yg,Lg,Bg,Mg=operators(general,zeta,phi,t)
    Pg=lam*general+R(a)
    assert zero(commutator(Yg,Pg)*e1-Bg*a+lam*Lg*zeta)
    assert zero(Bg*zeta-t*Lg*zeta)
    assert zero(commutator(general,Pg)*e1-Lg*a)
    print('PASS independent original9x8 operators, all zero-multiplier cases and second-chart ranks3,2,1.')
    print('PASS all universal operator identities, zero-multiplier structure, and second-chart determinant 1.')
    print('The rank formulas use the accompanying exact kernel/image proof; no finite-edge existence or AS assertion.')


if __name__=='__main__':main()
