#!/usr/bin/env python3
"""Exact support certificates for sixteen specified joint five-section data.

2026-12-02 / v1. Reuses the common exact coefficient algebra and rank
certificates. These are exact data, not whole scalar/diagonal/Jordan families.
The optimized coefficient product/Hessian routines permit the larger kernels;
three cases and all their Hessians were independently checked by direct
polynomial substitution. No random centre sampling or window existence claim.
"""
from __future__ import annotations
import argparse,json,sys
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parent))
import cubic_cone_genus_two_coefficients as c

YP=list(combinations_with_replacement(range(5),2))
LK=[(j,k) for j in range(4) for k in range(3+2*j)]
LI={key:i for i,key in enumerate(LK)}


def datum(kind,G):
    t,U,V=c.t,c.U,c.V
    z=sp.symbols('a0 a1 b0 b1 b2 b3 d0 d1 d2 d3')
    a0,a1,b0,b1,b2,b3,d0,d1,d2,d3=z
    f=(a0+a1*t)*U**2+(b0+b1*t+b2*t**2+b3*t**3)*U*V+t**(1 if kind=='node' else 2)*(d0+d1*t+d2*t**2+d3*t**3)*V**2
    btarget,dtarget=(b3,d3) if kind=='node' else (b1,d1)
    equations=[btarget-G[0]*b0-G[1]*d0,dtarget-G[2]*b0-G[3]*d0,
               f.subs({t:2,U:0,V:1}),f.subs({t:2,U:1,V:1}),d0+d1+d2+d3-a0-a1]
    C=sp.Matrix([[sp.diff(e,q) for q in z] for e in equations])
    base=[c.primitive(q) for q in C.nullspace()]
    assert len(base)==5
    g=[sp.expand(f.subs(dict(zip(z,q)))) for q in base]
    W=sp.Matrix([[sp.Poly(p,t,U,V).coeff_monomial(t**k*U**(2-j)*V**j) for j,k in c.INPUT_KEYS] for p in g])
    sections=[c.input_section(W.row(i)) for i in range(5)]
    kappa=[{(0,0):-1,(0,1):1},({(1,0):1,(1,3):1} if kind=='node' else {(1,0):1}),
           {(1,1 if kind=='node' else 2):1},{(1,2 if kind=='node' else 3):1}]
    return g,W,sections,kappa


def operators(sections,kappa):
    B=sp.zeros(24,20)
    for i in range(4):
        for a in range(5):
            for key,value in c.multiply(sections[a],kappa[i]).items(): B[LI[key],5*i+a]=value
    A=sp.zeros(216,150)
    products=[c.multiply(sections[a],sections[b]) for a,b in YP]
    for h,(i,j) in enumerate(c.PAIRS):
        for n,product in enumerate(products):
            for target,source in ([(i,j)] if i==j else [(i,j),(j,i)]):
                for key,value in c.multiply(product,kappa[source]).items(): A[54*target+c.OUT_INDEX[key],15*h+n]+=value
    return B,A


def product(v,w,same):
    out=[]
    for i,j in c.PAIRS:
        for a,b in YP:
            q=v[5*i+a]*w[5*j+b]
            if a!=b:q+=v[5*i+b]*w[5*j+a]
            if not same:
                q+=w[5*i+a]*v[5*j+b]
                if a!=b:q+=w[5*i+b]*v[5*j+a]
            out.append(q)
    return c.primitive(out)


def hessian(q):
    H=sp.zeros(50,5)
    for h in range(10):
        for n,(a,b) in enumerate(YP):
            H[5*h+a,b]=q[15*h+n]*(2 if a==b else 1)
            H[5*h+b,a]=q[15*h+n]*(2 if a==b else 1)
    return H


def tensor_support_certificate(tensors,E):
    """Prove either no rank-one tensor, or support in the input E-line.

    For every linear equation ell cutting out the E-supported tensors,
    certify ell^2 belongs to the linear span of the 2x2 minors.  This
    turns the determinantal equations into a linear support conclusion
    on geometric points without sampling combinations or using Groebner.
    """
    h=len(tensors);m=tensors[0].rows
    pairs=list(combinations_with_replacement(range(h),2))
    rows=[]
    for i,j in combinations(range(m),2):
        for a,b in combinations(range(5),2):
            row=[]
            for v,w in pairs:
                q=tensors[v][i,a]*tensors[w][j,b]-tensors[v][i,b]*tensors[w][j,a]
                if v!=w:
                    q+=tensors[w][i,a]*tensors[v][j,b]-tensors[w][i,b]*tensors[v][j,a]
                row.append(q)
            if any(row):rows.append(c.primitive(row))
    M=sp.Matrix(rows) if rows else sp.zeros(0,len(pairs))
    orthogonal,mc=c.exact_kernel(M)
    result={'minor_coefficient_shape':[M.rows,M.cols],
            'minor_coefficient_rank_certificate':mc,'orthogonal_basis':orthogonal}
    if not orthogonal:
        result['criterion']='No nonzero rank-one tensor; all centres excluded.'
        return result
    epi=sp.Matrix.hstack(*E.nullspace())
    projected=[q*epi for q in tensors]
    C=sp.Matrix([[q[i,j] for q in projected] for i in range(m) for j in range(epi.cols)])
    _,cc=c.exact_kernel(C)
    _,cols=c.modular_pivots(C.T)
    assert len(cols)==cc['rank']
    forms=[c.primitive(C.row(i)) for i in cols]
    membership=[]
    for ell in forms:
        square=[ell[a]*ell[b]*(1 if a==b else 2) for a,b in pairs]
        membership.append(all(sum(x*y for x,y in zip(square,q))==0 for q in orthogonal))
    result.update(outside_E_rank_certificate=cc,outside_E_forms=forms,
                  squared_forms_in_minor_span=membership)
    result['criterion']=('Every rank-one tensor is supported in the input E-line.'
                         if all(membership) else 'Unresolved tensor support.')
    return result


def analyze(kind,G,name):
    g,W,sections,kappa=datum(kind,G)
    B,A=operators(sections,kappa)
    v,bc=c.exact_kernel(B)
    k,ac=c.exact_kernel(A)
    products=[product(v[i],v[j],i==j) for i,j in combinations_with_replacement(range(len(v)),2)]
    SP=sp.Matrix(products).T
    _,sc=c.exact_kernel(SP)
    _,cols=c.modular_pivots(SP)
    sb=[products[i] for i in cols]
    assert len(sb)==sc['rank']
    assert A*sp.Matrix(sb).T==sp.zeros(216,len(sb))
    allcols=sp.Matrix(sb+k).T
    _,cols=c.modular_pivots(allcols)
    assert len(cols)==len(k)
    assert cols[:len(sb)]==list(range(len(sb)))
    decomp=[list(allcols.col(j)) for j in cols]
    hess=[hessian(q) for q in decomp]
    P=sp.Matrix.hstack(*hess[:len(sb)])
    rows,cols=c.modular_pivots(P.T)
    rankP=len(cols)
    NT=P.T.extract(rows,range(50)).to_DM().nullspace().to_Matrix()
    T=sp.Matrix([c.primitive(NT.row(i)) for i in range(NT.rows)])
    assert T*P==sp.zeros(T.rows,P.cols)
    _,tc=c.modular_pivots(T)
    assert len(tc)==50-rankP
    m=len(k)-len(sb)
    out={'kind':kind,'name':name,'G':G,'linear_dimension':len(v),'quadratic_dimension':len(k),
         'symmetric_product_dimension':len(sb),'polar_product_rank':rankP,'residual_dimension':m,
         'linear_rank_certificate':bc,'quadratic_rank_certificate':ac}
    if m:
        R=sp.Matrix.hstack(*hess[len(sb):]);Z=T*R
        zk,zc=c.exact_kernel(Z)
        tensors=[sp.Matrix(m,5,q) for q in zk]
        out.update(residual_rank=zc['rank'],tensor_kernel_dimension=len(zk),
                   tensor_ranks=[q.rank() for q in tensors],residual_rank_certificate=zc)
        E=sp.Matrix([[sp.Poly(p,c.t,c.U,c.V).coeff_monomial(x) for p in g] for x in (c.U**2,c.t*c.U**2)])
        out['negative_section_rank']=E.rank()
        out['tensor_plus_E_ranks']=[q.col_join(E).rank() for q in tensors]
        out['tensor_kernel']=[[int(x) for x in q] for q in zk]
        if tensors:
            out['support_certificate']=tensor_support_certificate(tensors,E)
            out['support_criterion']=out['support_certificate']['criterion']
    else:out.update(residual_rank=0,tensor_kernel_dimension=0,tensor_ranks=[])
    out.update(input_sections=[str(p) for p in g],linear_basis=v,
               decomposed_basis=[[int(x) for x in q] for q in decomp])
    assert out['linear_dimension']==4
    assert out['symmetric_product_dimension']==10
    assert out.get('negative_section_rank')==2
    assert out.get('support_criterion') in (
        'No nonzero rank-one tensor; all centres excluded.',
        'Every rank-one tensor is supported in the input E-line.')
    print(json.dumps({key:value for key,value in out.items() if key in ('kind','name','G','linear_dimension','quadratic_dimension','symmetric_product_dimension','polar_product_rank','residual_dimension','residual_rank','tensor_kernel_dimension','tensor_ranks','negative_section_rank','tensor_plus_E_ranks','support_criterion')},ensure_ascii=False,default=str),flush=True)
    return out


def main():
    p=argparse.ArgumentParser();p.add_argument('--kind',choices=('node','cusp','all'),default='all');p.add_argument('--json',type=Path);p.add_argument('--one');args=p.parse_args()
    data=[('scalar1',[1,0,0,1]),('scalar2',[2,0,0,2]),('scalar_minus1',[-1,0,0,-1]),
          ('diagonal12',[1,0,0,2]),('jordan1',[1,1,0,1]),('offdiagonal',[0,1,1,0]),
          ('skew',[0,1,-1,0])]
    results=[]
    for kind in (('node','cusp') if args.kind=='all' else (args.kind,)):
        for name,G in data+([('zero',[0,0,0,0]),('nilpotent',[0,1,0,0])] if kind=='cusp' else []):
            if args.one and name!=args.one:continue
            results.append(analyze(kind,G,name))
            if args.json:args.json.write_text(json.dumps({'version':1,'date':'2026-12-02','scope':'exact specified special data, not full families','results':results},indent=2)+'\n')

if __name__=='__main__':main()
