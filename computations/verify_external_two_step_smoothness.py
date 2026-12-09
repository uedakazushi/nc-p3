#!/usr/bin/env python3
"""Exact five-dimensional local family through supplied zero-correction rows.

Input: six 16-entry `relations` over Q(i,sqrt(2)); optional `two_step_diagonal`
[1,I,-1,-1] (conjugate for the negative sign). No source coefficient table or
source-derived tensor is stored. Constructs a polynomial tensor family,
checks two adjacent rank-six conditions, eliminates by units at the base
point, and checks its transverse differential. All-degree AS of the base
point is an external hypothesis. No all-closed-fiber AS conclusion is made.
"""
import argparse
import json
from itertools import product,combinations_with_replacement
from pathlib import Path
import sympy as sp
from verify_external_relation_deformations import K,mat,mk,null,piv,sub,words,ix
from verify_external_relation_families import top_equations,orbit_matrix
EXT=[sp.I,sp.sqrt(2)]


def simplify(q):return sp.cancel(q,extension=EXT)


def tensor_template(F,G,H,A,B,eta=0):
    t=[sp.S.Zero]*256
    for a,b,c,d in product(range(3),repeat=4):t[ix[(a,b,c,d)]]=F[3*a+b,3*c+d]
    for a,b in product(range(3),repeat=2):
        t[ix[(a,b,3,3)]]=t[ix[(3,3,a,b)]]=G[a,b]
        t[ix[(a,3,3,b)]]=H[a,b];t[ix[(3,b,a,3)]]=-H[a,b]
        t[ix[(a,3,b,3)]]=A[a,b];t[ix[(3,a,3,b)]]=B[a,b]
    t[ix[(3,3,3,3)]]=eta
    return sp.Matrix(t)


def normalized_base(data):
    assert all(not sp.sympify(v).has(sp.Float) for row in data['relations'] for v in row)
    R=mat(data['relations']);ann=null(R);assert R.shape==(6,16) and ann.shape==(16,10)
    W=null(top_equations(ann.to_Matrix()));assert W.shape==(256,1)
    w=[K.to_sympy(row[0])for row in W.to_list()]
    # A scalar normalization does not affect the classification or rank tests.
    scale=next(v for v in w if v);w=[simplify(v/scale)for v in w]
    gamma=[sp.sympify(v)for v in data.get('two_step_diagonal',['1','I','-1','-1'])]
    U=[2,3,0];odd=1
    tw={q:simplify(w[ix[q]]*gamma[q[2]]*gamma[q[3]])for q in words}
    F=sp.Matrix(9,9,lambda j,k:tw[(U[j//3],U[j%3],U[k//3],U[k%3])])
    A=sp.Matrix(3,3,lambda j,k:tw[(U[j],odd,U[k],odd)])
    B=sp.Matrix(3,3,lambda j,k:tw[(odd,U[j],odd,U[k])])
    G=sp.Matrix(3,3,lambda j,k:tw[(U[j],U[k],odd,odd)])
    H=sp.Matrix(3,3,lambda j,k:tw[(U[j],odd,odd,U[k])])
    base_template=tensor_template(F,G,H,A,B,tw[(odd,)*4]);order=U+[odd]
    assert all(simplify(base_template[ix[q]]-tw[tuple(order[i]for i in q)])==0 for q in words)
    assert A[0,1]!=0 and H[:2,:2].det()!=0
    P=sp.diag(1,1/A[0,1],1);Q=sp.eye(3);Q[:2,:2]=(P[:2,:2]*H[:2,:2]).inv().T
    J=sp.Matrix([[0,1,0],[-1,0,0],[0,0,0]]);E=sp.diag(1,1,0)
    assert (P*A*P.T-J).applyfunc(simplify)==sp.zeros(3)
    assert (Q*B*Q.T-J).applyfunc(simplify)==sp.zeros(3)
    assert (P*H*Q.T-E).applyfunc(simplify)==sp.zeros(3)
    assert (P*G*Q.T+E).applyfunc(simplify)==sp.zeros(3)
    C=sp.kronecker_product(P,Q);F0=(C*F*C.T).applyfunc(simplify)
    assert tw[(odd,)*4]==0
    return F0


def local_family(F0):
    I=[0,1,5,6];other=[j for j in range(9)if j not in I]
    alpha,beta,kappa,lam=F0[0,6],F0[1,5],F0[1,7],F0[5,8]
    assert all(v!=0 for v in [alpha,beta,kappa,lam])
    r=sp.Symbol('r');variables=[r];base={r:F0[5,6]}
    A=sp.Matrix([[0,0,0,alpha],[0,0,beta,0],[0,beta,0,r],[alpha,0,r,0]])
    assert A.subs(base)==F0.extract(I,I)
    assert simplify(A.det()-alpha**2*beta**2)==0
    inv=A.inv();g=sp.Matrix([-1,0,0,0,-1,0,0,0,0]);gp=g[I,:];v=inv*gp
    B=sp.zeros(5,4)
    for j,idx in enumerate(other):
        for k,col in enumerate(I[:3]):
            if (min(idx,col),max(idx,col))in [(1,7),(5,8)]:B[j,k]=F0[idx,col]
            else:
                x=sp.Symbol(f'x{idx}_{col}');variables.append(x);base[x]=F0[idx,col];B[j,k]=x
        B[j,3]=simplify((g[idx]-sum(B[j,k]*v[k]for k in range(3)))/v[3])
    assert len(variables)==14 and simplify((gp.T*inv*gp)[0])==0
    F=sp.zeros(9)
    for j,x in enumerate(I):
        for k,y in enumerate(I):F[x,y]=A[j,k]
    for j,x in enumerate(other):
        for k,y in enumerate(I):F[x,y]=F[y,x]=B[j,k]
    C=(B*inv*B.T).applyfunc(simplify)
    for j,x in enumerate(other):
        for k,y in enumerate(other):F[x,y]=C[j,k]
    assert F.subs(base).applyfunc(simplify)==F0
    # Exact first-cut Schur identities over the entire polynomial family.
    E0=F.row_join(g).col_join(g.T.row_join(sp.zeros(1)))
    complement=other+[9]
    assert (E0.extract(complement,complement)-E0.extract(complement,I)*inv*E0.extract(I,complement)).applyfunc(simplify)==sp.zeros(6)
    E1=sp.zeros(10)
    for j,k in product(range(9),repeat=2):E1[j,k]=F[(k%3)*3+j//3,(j%3)*3+k//3]
    h=sp.Matrix([1,0,0,0,1,0,0,0,0])
    for j in range(9):E1[j,9]=E1[9,j]=-h[j]
    assert E1==E1.T
    second=[0,3,5,9];rest=[j for j in range(10)if j not in second]
    AA=E1.extract(second,second);det=simplify(AA.det());assert simplify(det-kappa**2)==0
    BB=E1.extract(rest,second);DD=E1.extract(rest,rest)
    schur=(DD-BB*AA.inv()*BB.T).applyfunc(simplify)
    equations=[schur[j,k]for j,k in combinations_with_replacement(range(6),2)]
    J=sp.Matrix([[0,1,0],[-1,0,0],[0,0,0]]);H=sp.diag(1,1,0)
    tensor=tensor_template(F,-H,H,J,J)
    even=[4*a+b for a,b in product(range(3),repeat=2)]+[15]
    odd=[4*a+3 for a in range(3)]+[12+b for b in range(3)]
    for order,target in [((0,1,2,3),E0),((1,2,3,0),E1)]:
        def entry(row,col):
            q=(row//4,row%4,col//4,col%4)
            return tensor[ix[tuple(q[order.index(j)] for j in range(4))]]
        cut=sp.Matrix(16,16,entry);block=cut.extract(even,even)
        if order[0]==1:block=sp.diag(*([1]*9+[-1]))*block
        assert (block-target).applyfunc(simplify)==sp.zeros(10)
        assert cut.extract(even,odd)==sp.zeros(10,6)
        assert cut.extract(odd,even)==sp.zeros(6,10)
        assert len(piv(mat(cut.extract(odd,odd).tolist())))==2
    return variables,base,equations,tensor


def eliminate(variables,base,equations):
    variables=list(variables);unit_checks=0
    def at(q):return K.from_sympy(simplify(q.subs(base)))
    def canon(q):
        nonlocal unit_checks
        q=sp.cancel(q,*variables,extension=EXT);n,d=q.as_numer_denom();assert at(d)
        f=sp.Poly(n,*variables,domain=K)
        if f.is_zero:return sp.S.Zero
        for x in variables:
            xp=sp.Poly(x,*variables,domain=K)
            while True:
                quotient,rem=f.div(xp)
                if not rem.is_zero:break
                # Each removed factor is explicitly a unit at the base point.
                if at(x):f=quotient;unit_checks+=1
                elif at(quotient.as_expr()):f=xp;unit_checks+=1;break
                else:break
        return f.monic().as_expr()
    def unique(fs):return list(dict.fromkeys(canon(f)for f in fs if f))
    fs=unique(equations);steps=[]
    for name in ['x3_1','x7_0','x8_0','x3_5','x2_0','x4_0','x8_1','x4_1']:
        x=sp.Symbol(name);options=[]
        for j,f in enumerate(fs):
            p=sp.Poly(f,x)
            if p.degree()!=1:continue
            c=p.coeff_monomial(x)
            if at(c):options.append((sp.count_ops(c)*100+sp.count_ops(f),j,c))
        assert options,name
        _,j,c=min(options,key=lambda v:v[0]);value=sp.cancel(-(fs[j]-c*x)/c,*variables,extension=EXT)
        assert at(value)==at(x)
        fs=[f.subs(x,value)for k,f in enumerate(fs)if k!=j];variables.remove(x)
        fs=[f for f in unique(fs)if f];steps.append(name)
    assert len(variables)==6 and len(fs)==1
    derivatives=[at(sp.diff(fs[0],x))for x in variables]
    assert any(derivatives)
    return {'eliminated_variables':steps,'remaining_variables':[str(x)for x in variables],
            'remaining_equations':1,'final_gradient_rank':1,'smooth_family_dimension':5,
            'removed_coordinate_unit_factors':unit_checks}


def certificate(data):
    F0=normalized_base(data);vs,base,eqs,tensor=local_family(F0)
    J=mat([[sp.diff(f,x).subs(base)for x in vs]for f in eqs]);T=null(J)
    assert T.shape==(14,5)
    W=mat(tensor.subs(base).tolist());derivative=mat(tensor.jacobian(vs).subs(base).tolist())*T
    O=orbit_matrix(W)
    assert len(piv(O))==61 and len(piv(O.hstack(derivative)))==66
    result=eliminate(vs,base,eqs)
    return {'coefficient_field':'Q(i,sqrt(2))','initial_parameters':14,'initial_schur_equations':21,
            'relation_to_input':'exact invertible four-position coordinate comparison',
            'family_tangent_dimension':5,'affine_orbit_dimension':61,
            'orbit_plus_family_differential_rank':66,**result}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--input',required=True)
    args=parser.parse_args();data=json.loads(Path(args.input).read_text())
    print(json.dumps({'status':'PASS',**certificate(data)},indent=2))
