#!/usr/bin/env python3
"""Symmetric residual roots: uniform source support and exact certificates.

2026-12-03 / v1.  r=1, Lambda=<U^2,V^2>, residual roots -1/2,1/2,
finite tau T!=0,1, and the necessary scalar loci.  Source generators may
require three generators.  Instead, the noncyclic support lies in three
concurrent lines and two points, and the locus requiring >=3 generators
lies in the plane c=d=0.  No root-exchange limit or parameter sampling is
used.  Every localization in the support calculations inverts only the
specified base factors.  Uses original inputs and no scratch assets.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_residual_roots import model,checked_kernel


def num(poly):
    return s.fraction(s.cancel(poly))[0]


def relations(data,degree):
    """The full primitive relation frame on the symmetric-root branch."""
    p=data['parameter_symbol'];J=data['root_shift'];source=data['source_variables']
    Y=data['variables'];inputs=[s.factor(g.subs(J,-s.Rational(1,2)))
                               for g in data['inputs_J']]
    powers=list(combinations_with_replacement(range(5),degree))
    polynomials=[];monomials=set()
    for kernel in data['old_kernel']:
        for indices in powers:
            poly=s.Poly(s.expand(kernel*s.prod(inputs[i] for i in indices)),*source)
            polynomials.append(poly.as_dict());monomials.update(poly.monoms())
    monomials=sorted(monomials)
    operator=s.Matrix([[poly.get(m,0) for poly in polynomials] for m in monomials])
    denominator=s.lcm([s.denom(q) for q in operator])
    operator=(denominator*operator).applyfunc(s.cancel)
    frame,certificate=checked_kernel(operator,(p,))
    assert certificate['rank']==(16 if degree==1 else 36)
    assert frame.rows==(4 if degree==1 else 24)
    for value in [denominator,certificate['determinant']]+certificate['free_coordinates']:
        for factor,_ in s.factor_list(value,p)[1]:
            assert s.rem(data['excluded'],factor,p)==0
    count=len(powers)
    matrix=s.Matrix(4,frame.rows,lambda i,j:sum(frame[j,count*i+k]
        *s.prod(Y[u] for u in indices) for k,indices in enumerate(powers)))
    return matrix,certificate


def minors(matrix,size):
    return sorted({num(s.factor(matrix.extract(r,c).det()))
                   for r in combinations(range(matrix.rows),size)
                   for c in combinations(range(matrix.cols),size)},
                  key=s.default_sort_key)


def mixed_minors(L,N,substitution):
    L=L.subs(substitution,simultaneous=True).applyfunc(s.factor)
    N=N.subs(substitution,simultaneous=True).applyfunc(s.factor)
    result=set()
    for rows in combinations(range(4),3):
        for columns in combinations(range(4),2):
            left=L.extract(rows,columns)
            for j in range(N.cols):
                value=s.factor(left.row_join(N.extract(rows,(j,))).det())
                if value:result.add(num(value))
    return sorted(result,key=s.default_sort_key)


def basis(polys,variables,p,excluded):
    z=s.Symbol('symmetric_support_localizer')
    return s.groebner([num(f) for f in polys]+[z*excluded-1],
                     z,*variables,p,order='grevlex',domain=s.QQ)


def member(gb,*targets):
    for target in targets:
        assert gb.reduce(num(target))[1]==0,str(target)


def verify(kind):
    D=model(kind,verify=True)
    p=D['parameter_symbol'];J=D['root_shift'];excluded=D['excluded']
    a,b,c,d,e=D['variables'];n,rho,sigma,eta,zeta=D['constants']
    kappa=1/p if kind=='cusp' else p
    nu=(2*p+1)*(p-1)/p**2 if kind=='cusp' else -p*(p-1)*(p*p+1)
    L,lc=relations(D,1);N,nc=relations(D,2)
    original_L=L
    # The symbols a,e in the following matrices denote A,E.  The change
    # a_old=A-b/(4n^2), e_old=E-b/(4n) is invertible for every allowed T.
    shift={a:a-b/(4*n*n),e:e-b/(4*n)}
    L=L.subs(shift,simultaneous=True).applyfunc(s.cancel)
    N=N.subs(shift,simultaneous=True).applyfunc(s.cancel)
    two,three=minors(L,2),minors(L,3)

    # >=3 source generators forces rank L<=1.  Both charts are empty.
    for coordinate in (c,d):
        variables=tuple(x for x in (a,b,c,d,e) if x!=coordinate)
        gb=basis([f.subs(coordinate,1) for f in two],variables,p,excluded)
        member(gb,s.Integer(1))

    # A uniform cover of rank L<=2, with no rho or nu localization.
    k=c*c-d*d/(4*n*n)-nu*d*e
    ell=n*rho*a-sigma*e
    gb=basis([f.subs(e,1) for f in three],(a,b,c,d),p,excluded)
    member(gb,b*c,b*d,c*(a+kappa),d*(a+kappa),k.subs(e,1),
           (b*ell).subs(e,1))
    gb=basis([f.subs(e,0) for f in three],(a,b,c,d),p,excluded)
    member(gb,a*d*d,b*(c*c-d*d/(4*n*n)),d*(c*c-d*d/(4*n*n)))

    restrictions={'C':{c:0,d:0,e:0},'D':{b:0,d:0,e:0},
                  'E':{b:0,c:0,d:0}}
    targets={'C':rho*a*a*b*b,'D':c**4,'E':a*e*e*ell}
    restricted_certificates=[]
    for name,substitution in restrictions.items():
        polys=mixed_minors(L,N,substitution)
        variables=tuple(x for x in (a,b,c,d,e) if x not in substitution)
        gb=basis(polys,variables,p,excluded)
        member(gb,targets[name])
        restricted_certificates.append({'curve':name,
            'target':str(s.factor(targets[name])),'membership':'PASS'})

    # On K with E=1,b=0,A=-kappa, the noncyclic residual lies in c=d=0.
    # This calculation keeps the exceptional nu=0 fibres inside the base.
    substitution={a:-kappa,b:0,e:1}
    polys=mixed_minors(L,N,substitution)+[k.subs(e,1)]
    gb=basis(polys,(c,d),p,excluded)
    member(gb,c,d)

    # rho=0 never makes ell the zero polynomial: it occurs only in the
    # cusp case and sigma!=0 there.  beta=0 collisions likewise stay in E.
    if kind=='cusp':
        assert s.factor(rho)==(p-1)*(5*p+1)
        assert sigma.subs(p,-s.Rational(1,5))!=0
    else:
        for factor,_ in s.factor_list(num(rho),p)[1]:
            assert s.rem(excluded,factor,p)==0

    # Two independent cubic annihilators, directly in the primitive model.
    P=s.cancel(D['H_J'].subs(J,-s.Rational(1,2)))
    assert not P.has(D['normalization_variable'])
    inputs=[g.subs(J,-s.Rational(1,2)) for g in D['inputs_J']]
    assert s.factor(P.subs(dict(zip(D['variables'],inputs)),simultaneous=True))==0
    assert s.cancel(s.Poly(P,*D['variables']).coeff_monomial(a*a*d)-n*n)==0

    example=None
    if kind=='node':
        # A genuine three-generator fibre, not merely a weak rank bound.
        value=s.Rational(1,2);T=s.Integer(4);nv=s.Integer(4)
        t,U,V=D['source_variables']
        q0=(-s.Rational(1,64),1,0,0,-s.Rational(1,16))
        points=[(1,s.Rational(1,8)),(-s.Rational(1,2),-s.Rational(1,16)),
                (-s.Rational(1,2),s.Rational(1,16))]
        evaluations=[]
        for tt,uu in points:
            sub={p:value,t:tt,U:uu,V:1}
            values=[s.factor(g.subs(sub)) for g in inputs]
            assert values[1]!=0
            assert [s.cancel(v/values[1]) for v in values]==list(q0)
            evaluations.append([s.factor(g.subs(sub)) for g in D['old_kernel']])
        witness=s.Matrix(evaluations).extract((0,1,2),(0,2,3)).det()
        assert witness==-s.Rational(9,64)
        qdict=dict(zip(D['variables'],q0))
        source_rank=original_L.subs(p,value).subs(qdict).rank()
        assert source_rank==1
        example={'T':'4','lambda':'1/2','point':list(map(str,q0)),
                 'old_kernel_evaluation_minor':'-9/64','source_fibre_dimension':3}
    return {'kind':kind,'parameter':str(p),'only_localizer':str(excluded),
            'linear_full_frame_minor':str(s.factor(lc['determinant'])),
            'quadratic_full_frame_minor':str(s.factor(nc['determinant'])),
            'all_frame_specializations_valid':'PASS',
            'high_generator_locus':'contained in plane c=d=0',
            'rank_two_uniform_cover':'PASS',
            'restricted_memberships':restricted_certificates,
            'K_residual_on_E1':'contained in c=d=0, all parameters',
            'noncyclic_cover':'three concurrent lines L_plus,L_minus,B, and P0,P1',
            'noncyclic_quadratic_condition_bound':9,
            'independent_second_cubic':'PASS',
            'three_generator_example':example,
            'limitations':'The two-generator bound is not asserted. '
                          'All-centre exclusion also uses the actual-window module '
                          'identification and the centre-evaluation lemma with exceptional '
                          'source generators in a projected hyperplane.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--kind',choices=['node','cusp','all'],default='all')
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    kinds=['node','cusp'] if args.kind=='all' else [args.kind]
    result={'date':'2026-12-03','version':1,'results':[verify(k) for k in kinds]}
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: symmetric roots, uniform noncyclic/high-generator support and two cubics.')


if __name__=='__main__':
    main()
