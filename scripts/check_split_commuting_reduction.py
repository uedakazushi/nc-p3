#!/usr/bin/env python3
"""2026-12-02 / v1. Exact 15-variable quadratic chart for a split commuting pair.

The physical basis S is retained; imports resolve from this script directory.
No conclusion about irreducibility propagation, finite edges, or AS regularity.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as s
from itertools import product
from check_finite_edge_completion_moment import SL3, commutator, unit
from check_finite_edge_completion_search import fixed_input

F0=fixed_input()
CROSS=[x for x in product(range(3),repeat=4) if x[1]==1 or x[3]==1]
e2=s.eye(3)[:,1]
v=s.eye(3)[:,2]


def zero(A):
    return all(s.cancel(x)==0 for x in A)


def split_stage(S,aa,bb):
    """Return transformed F,G,Q,P and 15 parameters on the stated open set."""
    assert S.det()!=0 and S*s.ones(3,1)==v
    assert sum(aa)==sum(bb)==0
    assert len(set(aa))==len(set(bb))==3
    assert s.Matrix.hstack(s.ones(3,1),s.Matrix(aa),s.Matrix(bb)).det()!=0
    F=tuple(sum((S[j,i]*F0[j] for j in range(3)),s.zeros(3)) for i in range(3))
    for i in range(3):
        assert S[0,i]!=0 or S[2,i]!=0  # No pure-N column; n_i=0 is allowed.
    xx=s.symbols('x0:3');yy=s.symbols('y0:3');kap=s.symbols('kap')
    rho=S.inv()*e2
    G=tuple(xx[i]*F[i]+yy[i]*(F[i]**2-s.trace(F[i]**2)*s.eye(3)/3)
            +kap*rho[i]*unit(0,2) for i in range(3))
    return finish_stage(F,G,aa,bb,xx+yy+(kap,))


def split_stage_pure_n(S,aa,bb):
    assert S.det()!=0 and S*s.ones(3,1)==v
    assert sum(aa)==sum(bb)==0 and len(set(aa))==len(set(bb))==3
    assert s.Matrix.hstack(s.ones(3,1),s.Matrix(aa),s.Matrix(bb)).det()!=0
    pure=[i for i in range(3) if S[0,i]==S[2,i]==0]
    assert len(pure)==1
    p=pure[0];n=S[1,p];assert n!=0
    other=[i for i in range(3) if i!=p]
    F=tuple(sum((S[j,i]*F0[j] for j in range(3)),s.zeros(3)) for i in range(3))
    xx=s.symbols('x0:2');yy=s.symbols('y0:2');cc=s.symbols('c0:2');h,q=s.symbols('h q')
    G=[s.zeros(3) for _ in range(3)]
    for j,i in enumerate(other):
        G[i]=xx[j]*F[i]+yy[j]*(F[i]**2-s.trace(F[i]**2)*s.eye(3)/3)+cc[j]*unit(0,2)
    L=sum(cc[j]*S[0,i] for j,i in enumerate(other))
    M=sum(cc[j]*S[2,i] for j,i in enumerate(other))
    G[p]=(h-L/n)*unit(0,1)+(h+L/n)*unit(1,2)+q*unit(0,2)+(M/n)*(unit(1,0)+unit(2,1))
    return finish_stage(F,tuple(G),aa,bb,xx+yy+cc+(h,q))


def finish_stage(F,G,aa,bb,gparameters):
    diag=s.symbols('d0:8')
    matrices=[s.diag(diag[2*i],diag[2*i+1],-diag[2*i]-diag[2*i+1]) for i in range(4)]
    Q1,Q3,P1,P3=matrices
    for i,j in product(range(3),repeat=2):
        if i==j:continue
        C=commutator(G[i],F[j])
        Q1[i,j]=-C[0,1]/(bb[j]-bb[i])
        Q3[i,j]=-C[2,1]/(bb[j]-bb[i])
        P1[i,j]=-C[1,0]/(aa[i]-aa[j])
        P3[i,j]=-C[1,2]/(aa[i]-aa[j])
    Q=(Q1,s.diag(*aa),Q3)
    P=(P1,s.diag(*bb),P3)
    return F,G,Q,P,tuple(gparameters)+diag


def split_stage_general(S,aa,bb):
    """All physical S, including n_i=0 and pure-N fibers; exact QQ input."""
    assert S.det()!=0 and S*s.ones(3,1)==v
    assert sum(aa)==sum(bb)==0
    assert len(set(aa))==len(set(bb))==3
    assert s.Matrix.hstack(s.ones(3,1),s.Matrix(aa),s.Matrix(bb)).det()!=0
    F=tuple(sum((S[j,i]*F0[j] for j in range(3)),s.zeros(3)) for i in range(3))
    local=[];pure_n=0;zero_n=0
    for i in range(3):
        d,n,r=S[:,i]
        if n==0:
            assert d!=0
            zero_n+=1
            local.append((s.diag(1,-1,0),s.diag(0,1,-1),unit(0,2),unit(2,0)))
        elif d==r==0:
            pure_n+=1
            local.append((unit(0,1),unit(0,2),unit(1,2),unit(1,0)+unit(2,1)))
        else:
            local.append((F[i],F[i]**2-s.trace(F[i]**2)*s.eye(3)/3,unit(0,2)))
    assert pure_n<=1 and zero_n<=1
    tagged=[(i,H) for i in range(3) for H in local[i]]
    moment=s.Matrix.hstack(*(commutator(H,F[i]).reshape(9,1) for i,H in tagged))
    assert moment.rank()==(3 if zero_n else 2)
    K=moment.nullspace()
    assert len(K)==7+pure_n
    zz=s.symbols(f'g0:{len(K)}')
    coefficients=sum((z*k for z,k in zip(zz,K)),s.zeros(len(tagged),1))
    G=[s.zeros(3) for _ in range(3)]
    for coefficient,(i,H) in zip(coefficients,tagged):G[i]+=coefficient*H
    return finish_stage(F,tuple(G),aa,bb,zz)


def check_stage(stage,expected):
    F,G,Q,P,parameters=stage
    assert len(parameters)==expected
    assert s.Matrix([entry for H in G for entry in H]).jacobian(parameters[:-8]).rank()==expected-8
    assert zero(sum((commutator(G[i],F[i]) for i in range(3)),s.zeros(3)))
    linear=[];corner=[]
    for a,b,c,d in product(range(3),repeat=4):
        residual=commutator(G[a],F[c])[b,d]+commutator(Q[b],P[d])[a,c]
        (linear if b==1 or d==1 else corner).append(s.expand(residual))
    assert len(linear)==45 and all(x==0 for x in linear)
    assert len(corner)==36
    assert all(s.Poly(x,*parameters).total_degree()<=2 for x in corner)


def coordinates(H):
    assert s.trace(H)==0
    return s.Matrix([H[i,j] for i in range(3) for j in range(3) if i!=j]+[H[0,0],-H[2,2]])


def operator(F,A,B):
    columns=[]
    for block,H in product(range(7),SL3):
        values=[]
        for a,b,c,d in CROSS:
            value=0
            if block<3 and a==block:value+=commutator(H,F[c])[b,d]
            if block in (3,4) and b==2*(block-3) and d==1:value+=commutator(H,B)[a,c]
            if block in (5,6) and b==1 and d==2*(block-5):value+=commutator(A,H)[a,c]
            values.append(value)
        moment=commutator(H,F[block]) if block<3 else s.zeros(3)
        columns.append(s.Matrix(values+list(moment)))
    return s.Matrix.hstack(*columns)


def audit_physical_coordinates():
    """Assemble the original physical 45 equations and partial trace independently."""
    cases = [
        ('open',s.Matrix([[1,2,-3],[2,-3,1],[1,1,-1]]),39,41,15),
        ('one_n_zero',s.Matrix([[1,1,-2],[1,-1,0],[0,0,1]]),38,41,15),
        ('pure_N',s.Matrix([[0,1,-1],[1,1,-2],[0,0,1]]),38,40,16),
        ('pure_N_and_n_zero',s.Matrix([[0,1,-1],[1,0,-1],[0,0,1]]),37,40,16),
    ]
    aa=(-1,0,1); bb=(1,2,-3)
    rank=lambda M: len(s.polys.matrices.DomainMatrix.from_Matrix(M).to_field().rref()[1])
    for name,S,cross_rank,total_rank,dimension in cases:
        Si=S.inv(); A=S*s.diag(*aa)*Si; B=S*s.diag(*bb)*Si
        explicit=split_stage if dimension==15 else split_stage_pure_n
        F,G,Q,P,variables=explicit(S,aa,bb)
        physical=operator(F0,A,B)
        transformed=operator(F,s.diag(*aa),s.diag(*bb))
        adj=s.Matrix.hstack(*(coordinates(S*H*Si) for H in SL3))
        variable_change=s.diag(s.kronecker_product(S,s.eye(8)),adj,adj,adj,adj)
        residual_change=s.Matrix(45,45,lambda row,col:
            Si[CROSS[row][0],CROSS[col][0]]*S[CROSS[col][2],CROSS[row][2]]
            if CROSS[row][1]==CROSS[col][1] and CROSS[row][3]==CROSS[col][3] else 0)
        assert transformed==s.diag(residual_change,s.eye(9))*physical*variable_change
        assert rank(transformed[:45,:])==cross_rank and rank(transformed)==total_rank
        parameter_vector=s.Matrix.vstack(*(coordinates(M) for M in (*G,Q[0],Q[2],P[0],P[2])))
        basis=parameter_vector.jacobian(variables)
        assert basis.shape==(56,dimension) and rank(basis)==dimension
        assert zero(transformed*basis) and 56-total_rank==dimension
        print('PASS physical coefficient audit:',name,cross_rank,total_rank,dimension,flush=True)
        if name=='open':
            Gphysical=tuple(sum((S[i,j]*G[j] for j in range(3)),s.zeros(3)) for i in range(3))
            Qphysical=tuple(S*M*Si for M in Q); Pphysical=tuple(S*M*Si for M in P)
            for b,d in product(range(3),repeat=2):
                old=s.Matrix(3,3,lambda a,c:commutator(Gphysical[a],F0[c])[b,d]
                             +commutator(Qphysical[b],Pphysical[d])[a,c])
                new=s.Matrix(3,3,lambda a,c:commutator(G[a],F[c])[b,d]
                             +commutator(Q[b],P[d])[a,c])
                assert zero(new-Si*old*S)
            print('PASS all81 physical residual transformations as polynomial identities.')


def main():
    d,n,r=s.symbols('d n r')
    T=d*F0[0]+n*F0[1]+r*F0[2]
    positions=((1,0),(1,1),(1,2),(0,1),(2,1))
    C=s.Matrix([[commutator(H,T)[i,j] for H in SL3] for i,j in positions])
    assert s.factor(C[:,(2,4,5,6,7)].det())==6*d*n**4
    assert s.factor(C[:,(0,2,4,6,7)].det())==3*n**4*r
    for H in (T,T*T-s.trace(T*T)*s.eye(3)/3,unit(0,2)):
        assert all(s.expand(commutator(H,T)[i,j])==0 for i,j in positions)
    assert C.subs({d:0,n:1,r:0}).rank()==4
    print('PASS universal 5-by-8 row/column constraints; minors 6*d*n^4 and 3*n^4*r; pure-N jump.')

    S=s.Matrix([[1,2,-3],[2,-3,1],[1,1,-1]])
    check_stage(split_stage(S,(-1,0,1),(1,2,-3)),15)
    print('PASS all 45 equations and the partial trace as polynomial identities in all 15 variables.')
    print('PASS remaining 36 equations have degree at most two; physical S is nontrivial and retained.')
    cases=[
        (s.Matrix([[1,2,-3],[2,-3,1],[1,1,-1]]),15),
        (s.Matrix([[0,1,-1],[1,1,-2],[0,1,0]]),16),
        (s.Matrix([[1,2,-3],[0,1,-1],[1,2,-2]]),15),
        (s.Matrix([[0,1,-1],[1,0,-1],[0,1,0]]),16),
    ]
    for S,expected in cases:
        check_stage(split_stage_general(S,(-1,0,1),(1,2,-3)),expected)
        explicit=split_stage if expected==15 else split_stage_pure_n
        check_stage(explicit(S,(-1,0,1),(1,2,-3)),expected)
    print('PASS all four physical-basis strata: zero/nonzero n_i and pure/nonpure N; dimensions 15,16,15,16.')
    audit_physical_coordinates()


if __name__=='__main__':
    main()
