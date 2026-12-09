#!/usr/bin/env python3
"""Exact weighted polynomial limits and first Poisson directions.

Input JSON contains a rational CY tensor (256 entries), four integer weights,
and optionally two rational quadratic Casimirs in a,b,c,d. No external
source coefficients are included. All-degree AS is a separate proof input.
The entire Jacobi/divergence tangent matrix is used, not a sampled minor.
"""
import argparse
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
import sympy as s
from verify_external_finite_window import linear_certificate


def check(data):
    words=list(product(range(4),repeat=4));ix={w:i for i,w in enumerate(words)}
    w=s.Matrix([s.Rational(v)for v in data['tensor']]);assert len(w)==256 and any(w)
    assert all(w[n]+w[ix[u[1:]+u[:1]]]==0 for n,u in enumerate(words))
    weight=data['weights'];assert len(weight)==4 and all(isinstance(v,int)for v in weight)
    degrees=[sum(weight[j]for j in u)-sum(weight)for u in words]
    assert all(d>=0 for d,v in zip(degrees,w)if v)
    scale=w[ix[(0,1,2,3)]];assert scale
    for n,u in enumerate(words):
        expected=0
        if len(set(u))==4:expected=scale*(-1)**sum(u[a]>u[b]for a in range(4)for b in range(a+1,4))
        assert (w[n]if degrees[n]==0 else 0)==expected
    raw,piv=w.reshape(16,16).T.to_DM(domain=s.QQ).rref();assert len(piv)==6
    R=raw.to_Matrix()[:6,:];pairs=list(combinations(range(4),2));cols=[4*i+j for i,j in pairs]
    chart=R[:,cols];assert chart.det()!=0;R=chart.inv()*R
    x=s.symbols('a b c d');P=s.zeros(4);excesses=set()
    for n,(i,j)in enumerate(pairs):
        base=s.zeros(1,16);base[0,4*i+j]=1;base[0,4*j+i]=-1
        for h,v in enumerate(R[n,:]-base):
            if not v:continue
            excess=weight[h//4]+weight[h%4]-weight[i]-weight[j]
            assert excess>0;excesses.add(excess)
            if excess==1:P[i,j]-=v*x[h//4]*x[h%4]
        P[i,j]=s.expand(P[i,j]);P[j,i]=-P[i,j]
    assert any(P)
    divergence=[sum(s.diff(P[i,j],x[i])for i in range(4))for j in range(4)]
    assert all(s.expand(v)==0 for v in divergence)
    for i,j,k in combinations(range(4),3):
        assert s.expand(sum(P[i,h]*s.diff(P[j,k],x[h])+P[j,h]*s.diff(P[k,i],x[h])+P[k,h]*s.diff(P[i,j],x[h])for h in range(4)))==0
    mon=[x[i]*x[j]for i,j in combinations_with_replacement(range(4),2)]
    variables=s.symbols('u:60');V=s.zeros(4)
    for n,(i,j)in enumerate(pairs):
        V[i,j]=sum(variables[10*n+h]*m for h,m in enumerate(mon));V[j,i]=-V[i,j]
    equations=[]
    for j in range(4):equations+=s.Poly(sum(s.diff(V[i,j],x[i])for i in range(4)),x).coeffs()
    for i,j,k in combinations(range(4),3):
        value=sum(P[i,h]*s.diff(V[j,k],x[h])+V[i,h]*s.diff(P[j,k],x[h])+P[j,h]*s.diff(V[k,i],x[h])+V[j,h]*s.diff(P[k,i],x[h])+P[k,h]*s.diff(V[i,j],x[h])+V[k,h]*s.diff(P[i,j],x[h])for h in range(4))
        equations+=s.Poly(value,x).coeffs()
    matrix=s.linear_eq_to_matrix(equations,variables)[0];rank=matrix.to_DM(domain=s.QQ).rank()
    out={'result':'PASS','field':'Q','weights':weight,'polynomial_limit_coefficient':str(scale),'relation_excesses':sorted(excesses),'first_poisson_coefficients':{''.join('abcd'[j]for j in p):str(P[p[0],p[1]])for p in pairs},'full_jacobi_divergence_matrix':list(matrix.shape),'exact_matrix_rank':rank,'poisson_tangent_dimension':60-rank}
    if 'quadrics' in data:
        F,G=[s.sympify(v,locals=dict(zip('abcd',x)))for v in data['quadrics']]
        assert all(s.Poly(v,x,domain=s.QQ).total_degree()==2 for v in (F,G))
        assert all(s.expand(v)==0 for f in (F,G)for v in P*s.Matrix([s.diff(f,z)for z in x]))
        J=s.zeros(4)
        for i,j in pairs:
            k,l=[h for h in range(4)if h not in(i,j)];perm=(i,j,k,l);sign=(-1)**sum(perm[a]>perm[b]for a in range(4)for b in range(a+1,4))
            J[i,j]=s.expand(sign*(s.diff(F,x[k])*s.diff(G,x[l])-s.diff(F,x[l])*s.diff(G,x[k])));J[j,i]=-J[i,j]
        scale=next(s.cancel(P[i,j]/J[i,j])for i,j in pairs if J[i,j]);assert scale.is_Rational and scale!=0
        assert all(s.expand(v)==0 for v in P-scale*J)
        out['jacobian_pencil']={'quadrics':list(map(str,(F,G))),'factor':str(scale)}
    prime=data.get('prime',97)
    residues=[int(s.numer(v))*pow(int(s.denom(v)),-1,prime)%prime for v in w]
    out['two_cut_bounds']=linear_certificate({'prime':prime,'tensor':residues})
    opposite=s.Matrix(16,16,lambda r,c:w[ix[(r//4,c//4,r%4,c%4)]]);
    out['exact_opposite_rank']=opposite.to_DM(domain=s.QQ).rank()
    out['scope']='Exact finite algebra; all-degree AS and component membership require the stated mathematical inputs.'
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('input',type=Path);args=parser.parse_args()
    print(json.dumps(check(json.loads(args.input.read_text())),indent=2))
