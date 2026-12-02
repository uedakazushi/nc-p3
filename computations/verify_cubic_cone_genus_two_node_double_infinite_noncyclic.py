#!/usr/bin/env python3
"""Uniform D2 support bound for node double-infinity models.

2026-12-03 / v1. r*tau*(r-tau)!=0, g12=1, detG=r/tau; all u,w.
Only original polynomial linear/quadratic relations are used. The main
frame is allowed to degenerate: two directly reconstructed boundary
frames cover u=0 and w=0,u!=0. No generic-kernel specialization or
cached matrices are used. The support bound is set-theoretic, not a
Fitting-scheme equality. Python 3 + SymPy.
"""
from __future__ import annotations
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_nontriangular_infinite_source as source
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from verify_cubic_cone_genus_two_nontriangular_double_infinite_source import model,linear_frame


def zcheck(f):
    assert s.cancel(f)==0,s.factor(f)


def original_quadratic_operator(data):
    sv=data['source_variables'];ground=s.QQ.poly_ring(*data['parameters'])
    fs=[s.Poly(f,*sv) for f in data['inputs']]
    den=s.lcm([s.denom(c) for f in fs for c in f.coeffs()])
    assert source.unit_on_chart(den,'node')
    fs=[s.Poly(s.expand(f.as_expr()*den),*sv,domain=ground) for f in fs]
    ks=[s.Poly(k,*sv,domain=ground) for k in data['old_kernel']]
    powers=list(combinations_with_replacement(range(5),2));polys=[];monomials=set()
    for k in ks:
        for i,j in powers:
            p=k*fs[i]*fs[j];polys.append(p.as_dict());monomials.update(p.monoms())
    monomials=sorted(monomials)
    D=s.Matrix([[p.get(m,0) for p in polys] for m in monomials])
    return D,powers,monomials


def relation_matrix(B,powers):
    return s.Matrix(4,B.rows,lambda i,j:sum(B[j,15*i+k]*s.prod(source.VARIABLES[t] for t in power)
                     for k,power in enumerate(powers)))


def schur(T,sub,rows,columns):
    T=T.subs(sub,simultaneous=True);pivot=T.extract(rows,columns)
    other=[i for i in range(4) if i not in rows]
    return pivot.det(),T.extract(other,range(T.cols))-T.extract(other,columns)*pivot.inv()*T.extract(rows,range(T.cols))


def verify():
    data=model('node');D,powers,monomials=original_quadratic_operator(data)
    r,tau,u,w=source.r,source.tau,source.u,source.w
    a,b,c,d,e=source.VARIABLES
    cert={};B=polynomial_kernel(D,data['parameters'],certificate=cert,
                                row_priority=[m[1] for m in monomials])
    assert cert['rank']==36 and B.shape==(24,60)
    N=relation_matrix(B,powers);L=linear_frame('node');T=L.row_join(N)
    source.original_identities(data,L,1);source.original_identities(data,N,2)
    pivot,E=schur(T,{e:1},[1,2],[2,3]);zcheck(pivot-r**2)
    zcheck(E[0,1]-E[0,27]-(d*tau-1))
    zcheck(E[0,12].subs(d,1/tau)-(c-1/tau**2-tau*w))
    zcheck(E[0,7].subs(d,1/tau)-r*(b+r-tau*u*w))
    forced={b:tau*u*w-r,c:tau*w+1/tau**2,d:1/tau}
    zcheck(E[1,12].subs(forced,simultaneous=True)-a*(r-tau)**2/tau)
    # e=0,d!=0 is already excluded by the linear columns.
    pivot,E_d=schur(T,{e:0,d:1},[1,3],[1,3]);zcheck(pivot+1);zcheck(E_d[0,2]+tau)
    # On e=d=0,c=1 the two original minors split b=u from b!=u.
    Lc=L.subs({e:0,d:0,c:1})
    zcheck(Lc.extract([1,2,3],[0,1,2]).det()-r**3*tau**2*a*(u-b))
    zcheck(Lc.extract([0,2,3],[0,1,2]).det()-r**2*tau**2*(u-b)*(tau*b+r-tau*u))
    records=[]
    # In each row the displayed coefficient is a unit on that stratum.
    # Only one selected quadratic column per frame is needed below.
    cases=[('u*w_nonzero',{},data['parameters'],T,9,
            [r**2*tau**2*u**2*w,-tau**2*u**2*w,-r**2*tau**3*u**2*w]),
           ('u_zero',{u:0},(r,tau,w),None,23,
            [-r**5,r**3,r**5*tau]),
           ('w_zero_u_nonzero',{w:0},(r,tau,u),None,8,
            [r**4*tau*u,-r**2*tau*u,-r**4*tau**2*u])]
    for tag,sub,params,TT,column,factors in cases:
        if TT is None:
            cb={};BB=polynomial_kernel(D.subs(sub),params,certificate=cb)
            assert cb['rank']==36 and BB.shape==(24,60)
            NN=relation_matrix(BB,powers);LL=L.subs(sub);TT=LL.row_join(NN)
            special=dict(data,inputs=[s.factor(f.subs(sub)) for f in data['inputs']],parameters=params)
            source.original_identities(special,NN,2)
        else:cb=cert
        charts=[({e:0,d:0,c:1,b:u-r/tau,a:0},[2,3],[1,2],0,factors[0]),
                ({e:0,d:0,c:1,b:u},[0,2],[0,1],1,factors[1]*(a+r**2)),
                ({e:0,d:0,c:0,b:1},[0,3],[0,2],1,factors[2]*(a*r+1))]
        for ss,rows,cols,row,expected in charts:
            ss={k:s.sympify(v).subs(sub) for k,v in ss.items()}
            pivot,F=schur(TT,ss,rows,cols)
            assert source.unit_on_chart(pivot,'node')
            zcheck(F[row,column]-expected)
        records.append({'stratum':tag,'kernel_dimension':24,
                        'original_selected_maximal_minor':str(s.factor(cb['determinant'])),
                        'selected_joined_column':column,
                        'three_nonzero_factors':list(map(str,factors))})
    return {'date':'2026-12-03','version':1,'status':'PASS',
       'scope':'node, double infinity; r*tau*(r-tau)!=0; all u,w; g12=1',
       'source_D2_upper_bound':[
         '[1:0:0:0:0]',
         '[0:tau*u*w-r:tau*w+1/tau^2:1/tau:1]',
         '[-r^2:u:1:0:0]',
         '[-1/r:1:0:0:0]'],
       'support_cardinality_at_most':4,'strata':records,
       'Fitting_scheme_equality_claimed':False,
       'full_kernel_completeness_used_for_support_bound':False,
       'all_centre_exclusion_uses_written_smooth_quartic_obstruction':True}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all node double-infinity parameters, D2 contained in four explicit points; u=0,w=0 covered.',flush=True)


if __name__=='__main__':main()
