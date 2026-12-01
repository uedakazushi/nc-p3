#!/usr/bin/env python3
"""2026-12-02 / v1. Exact checks for fixed-F reconstruction and the rank-T-one strata.

Run: python scripts/check_fixed_edge_reconstruction.py. Reuses its companion operator and centralizer checker.
This is an exact arithmetic certificate accompanying a hand proof; no claim of
formal proof, new AS examples, or nonexistence on the rank-Z-one/two loci.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as s
from check_finite_edge_completion_moment import INDEX, ROW, SL3, commutator, companion_operator, unit
from check_finite_edge_completion_search import fixed_input


def reconstruct(T):
    """T[b][d]=[Q_b,P_d], b=0,1. Return the three trace-zero G matrices."""
    e1,e2,v=(s.eye(3)[:,i] for i in range(3))
    entries={
        (0,0):-(2*T[0][1]*e2+T[1][2]*e2)/3,
        (1,1):(T[0][1]*e2-T[1][2]*e2)/3,
        (2,2):(T[0][1]*e2+2*T[1][2]*e2)/3,
        (0,1):-T[0][1]*e1,
        (0,2):-T[0][2]*e1/2,
        (1,0):T[1][0]*e1,
        (1,2):-T[1][2]*e1,
        (2,0):T[1][0]*e2,
        (2,1):T[1][0]*e1+T[1][1]*e2,
    }
    return tuple(s.Matrix(3,3,lambda i,j:entries[i,j][a]) for a in range(3))


def check_complete_first_two_rows():
    F=fixed_input()
    A=companion_operator(F,(s.zeros(3),)*3)[:,:24]
    rows=[r for r,idx in enumerate(INDEX) if idx[1]<2]
    Ar=A[rows,:]
    R=s.zeros(30,81)
    r=0
    for b,d in ((0,1),(0,2),(1,1),(1,2)):
        for a in range(3):
            R[r,ROW[a,b,2,d]]=1
            r+=1
    patterns=[[(1,0,1,1)],
              [(0,1,2,1),(0,0,1,-1),(1,0,2,1)],
              [(0,0,0,1)],
              [(0,1,0,1),(1,0,0,-1)],
              [(0,2,0,2),(0,0,2,-1)],
              [(1,2,0,1),(1,0,2,-1)]]
    for pattern in patterns:
        for a in range(3):
            for b,c,d,coef in pattern:
                R[r,ROW[a,b,c,d]]=coef
            r+=1
    assert R*A==s.zeros(30,24)
    assert Ar.rank()==24 and R.rank()==30
    assert all(R[:,r]==s.zeros(30,1) for r,idx in enumerate(INDEX) if idx[1]==2)
    # Test the explicit inverse on every basis column of the G map.  Since
    # the 30 independent relations span its annihilator, this checks the
    # displayed formula for every compatible right-hand side.
    for j in range(24):
        rhs=-A[:,j]
        T=[[s.Matrix(3,3,lambda a,c:rhs[ROW[a,b,c,d]]) for d in range(3)] for b in range(2)]
        G=reconstruct(T)
        expected=tuple(SL3[j%8] if a==j//8 else s.zeros(3) for a in range(3))
        assert G==expected
    print('PASS 54 first-two-row equations: rank(G-map)=24; exactly 30 independent relations; explicit inverse.')


def check_column_reconstruction():
    F=fixed_input()
    v=s.eye(3)[:,2]
    X=unit(0,2)+unit(1,0)
    pairs=[(X,X+unit(0,1)+unit(2,0),2),
           (X,X+unit(0,1)+unit(2,1),1),
           (X,2*X,0),
           (unit(1,2)+unit(2,0),s.diag(1,-2,1),1)]
    end_basis=tuple(unit(i,j) for i in range(3) for j in range(3))
    for X,Y,rank_z in pairs:
        w=X*v
        alpha,beta=s.symbols('alpha beta')
        sol=s.solve(list(Y*v-alpha*w-beta*v),(alpha,beta))
        Z=Y-sol[alpha]*X-sol[beta]*s.eye(3)
        assert Z*v==s.zeros(3,1) and Z.rank()==rank_z
        n=next(s.eye(3)[:,i] for i in range(3) if s.Matrix.hstack(v,w,s.eye(3)[:,i]).det()!=0)
        S=s.Matrix.hstack(v,w,n)
        columns=[]
        for u in Z.nullspace():
            columns.append(s.Matrix.hstack(u,X*u,s.zeros(3,1))*S.inv())
        for q in s.eye(3).columnspace():
            columns.append(s.Matrix.hstack(s.zeros(3,1),s.zeros(3,1),q)*S.inv())
        C=s.Matrix.hstack(*[(commutator(X,H)*v).col_join(commutator(Y,H)*v) for H in end_basis])
        V=s.Matrix.hstack(*[s.Matrix(list(H)) for H in columns])
        assert C*V==s.zeros(6,len(columns))
        assert V.rank()==len(columns)==6-rank_z==9-C.rank()
        trace=s.Matrix([[s.trace(H)for H in end_basis]])
        assert 9-C.col_join(trace).rank()==5-rank_z
        for H in columns:
            assert H==s.Matrix.hstack(H*v,X*(H*v),H*n)*S.inv()
    # Symbolic check of the rank-Z-two scalar-plane expression.  The only
    # input needed is Yv=alpha Xv+beta v, and the expression solves the
    # commutator constraints on both columns identically.
    xx=s.symbols('x0:9'); X=s.Matrix(3,3,xx)
    alpha,beta=s.symbols('alpha beta');zz=s.symbols('z0:6')
    Z=s.Matrix([[zz[0],zz[1],0],[zz[2],zz[3],0],[zz[4],zz[5],0]])
    Y=alpha*X+beta*s.eye(3)+Z
    phi=s.Matrix([[-X[1,2],X[0,2],0]])
    aa=s.Matrix(s.symbols('a0:3'))
    H=aa*phi-(phi*aa)[0]*s.eye(3)/3
    assert s.trace(H)==0
    assert (commutator(X,H)*v).applyfunc(s.expand)==s.zeros(3,1)
    assert (commutator(Y,H)*v).applyfunc(s.expand)==s.zeros(3,1)
    print('PASS column reconstruction on ranks Z=0,1,2, including ker Z different from W; symbolic scalar-plane formula.')


def check_rank_z_zero():
    F=fixed_input()
    alpha=s.symbols('alpha',nonzero=True)
    l=s.Matrix([[-alpha,1,0]])
    C=s.Matrix.hstack(*[s.Matrix([entry for f in F for entry in l*commutator(H,f)]) for H in SL3])
    ns=C.nullspace()
    H=s.diag(2,-1,-1)-3*alpha*unit(2,1)
    h=s.Matrix([0,0,0,0,0,-3*alpha,2,1])
    assert C*h==s.zeros(9,1) and len(ns)==1 and ns[0]==h
    # An exact minor valid on the whole alpha != 0 chart, so the symbolic
    # generic-nullspace computation does not drop exceptional parameters.
    C1=C.subs(alpha,1);_,cols=C1.rref();_,rows=C1[:,list(cols)].T.rref()
    determinant=s.factor(C[list(rows),list(cols)].det())
    assert determinant!=0 and len(cols)==7
    assert set(s.Poly(determinant,alpha).monoms())=={(2,)}
    z1,z3=s.symbols('z1 z3');z=s.Matrix([z1,0,z3]);Fz=z1*F[0]+z3*F[2]
    assert s.Matrix([[1,0,0]])*Fz==s.Matrix([[-z1,0,0]])
    assert s.Matrix([[0,1,0]])*Fz==s.zeros(1,3)
    print('PASS rank-Z-zero exclusion: contracted centralizer kernel exactly k*H_alpha; 7-minor =',determinant)
    print('PASS Q1=0 or Q2=0: the one-edge residual contains the whole z2=0 projective line.')


def check_six_by_six_obstruction():
    X=s.Matrix(3,3,s.symbols('x0:9'));Y=s.Matrix(3,3,s.symbols('y0:9'))
    r,t=s.symbols('r t');phi=s.Matrix([[r,t,0]])
    aa=s.Matrix(s.symbols('a0:3'));bb=s.Matrix(s.symbols('b0:3'))
    e1,e2=(s.eye(3)[:,i]for i in range(2))
    A=r*Y-(phi*Y*e1)[0]*s.eye(3)
    B=r*Y+t*X-((phi*X*e2)[0]+(phi*Y*e1)[0])*s.eye(3)
    C=r*X-(phi*X*e1)[0]*s.eye(3)
    P2=aa*phi-(phi*aa)[0]*s.eye(3)/3
    P3=bb*phi-(phi*bb)[0]*s.eye(3)/3
    assert (commutator(Y,P2)*e1-A*aa).applyfunc(s.expand)==s.zeros(3,1)
    assert (commutator(X,P3)*e2-commutator(X,P2)*e1+commutator(Y,P3)*e1-B*bb+C*aa).applyfunc(s.expand)==s.zeros(3,1)
    # If P2=P3=0, the reconstructed G commute with E31 independently of P1.
    T11=s.Matrix(3,3,s.symbols('h0:9'));T21=s.Matrix(3,3,s.symbols('k0:9'))
    G=reconstruct([[T11,s.zeros(3),s.zeros(3)],[T21,s.zeros(3),s.zeros(3)]])
    assert all(commutator(H,unit(2,0))==s.zeros(3) for H in G)
    X=unit(0,2)+unit(1,0);Y=X+unit(0,1)+unit(2,0);phi=s.Matrix([[0,1,0]])
    A=-(phi*Y*e1)[0]*s.eye(3)
    B=X-((phi*X*e2)[0]+(phi*Y*e1)[0])*s.eye(3)
    assert (Y-X).rank()==2 and A.det()==B.det()==-1
    print('PASS symbolic six-by-six triangular obstruction and nonvanishing example; P2=P3=0 forces C_G nonzero.')


if __name__=='__main__':
    check_complete_first_two_rows()
    check_column_reconstruction()
    check_rank_z_zero()

    check_six_by_six_obstruction()
