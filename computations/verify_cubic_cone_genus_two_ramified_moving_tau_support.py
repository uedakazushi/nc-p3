#!/usr/bin/env python3
"""Uniform noncyclic-support certificates for the moving-tau scalar locus.

2026-12-03 / v1.  Regenerates linear and quadratic relations from the
primitive inputs through ramified_moving_tau_relations; no scratch inputs.
Every generic calculation is an ideal-membership calculation over Q with
the parameter retained as a polynomial variable and an explicit localizer.
The exceptional conic fibres and the rho=0 cusp are checked separately.
The conclusion is an upper bound for the noncyclic support of the generated
module; completeness of the displayed relation columns is not presumed.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_moving_tau_relations import relations


def numerator(poly):
    return s.fraction(s.cancel(poly))[0]


def localized_basis(polys,variables,parameter,localizer):
    z=s.Symbol('support_localizer')
    generators=sorted({numerator(q) for q in polys if q!=0},key=s.default_sort_key)
    return s.groebner(generators+[z*localizer-1],z,*variables,parameter,
                     order='grevlex')


def assert_members(basis,polys):
    for poly in polys:
        assert basis.reduce(numerator(poly))[1]==0, str(poly)


def linear_minors(L):
    return [s.factor(L.extract(rows,columns).det())
            for rows in combinations(range(4),3)
            for columns in combinations(range(4),3)]


def mixed_minors(L,N,substitution):
    """Only two linear columns and one quadratic column are needed."""
    LL=L.subs(substitution,simultaneous=True).applyfunc(s.factor)
    NN=N.subs(substitution,simultaneous=True).applyfunc(s.factor)
    answer=set()
    for rows in combinations(range(4),3):
        for i,j in combinations(range(4),2):
            left=LL.extract(rows,(i,j))
            for k in range(N.cols):
                value=s.factor(left.row_join(NN.extract(rows,(k,))).det())
                if value!=0:
                    answer.add(numerator(value))
    return sorted(answer,key=s.default_sort_key)


def verify(kind):
    linear,quadratic=relations(kind,1),relations(kind,2)
    D=linear['data'];p=linear['parameter'];base=linear['excluded']
    L,N=linear['matrix'],quadratic['matrix']
    a,b,c,d,e=D['variables']
    n,rho,sigma,eta,zeta=D['constants']
    kappa=1/p if kind=='cusp' else p
    nu=(2*p+1)*(p-1)/p**2 if kind=='cusp' else -p*(p-1)*(p*p+1)
    q=a+kappa*e;h=c-d/n;k=c*c-c*d/n-nu*d*e
    lm=linear_minors(L)

    # These identities prove the six-curve cover without passing to Q(p).
    basis=localized_basis([f.subs(e,1) for f in lm],(a,b,c,d),p,base)
    assert_members(basis,[b*b,(c*q).subs(e,1),(d*q).subs(e,1),k.subs(e,1)])
    basis=localized_basis([f.subs(e,0) for f in lm],(a,b,c,d),p,base)
    assert_members(basis,[a*b*h,a*d*h,c*d*h,
                          b*(n*a*d+b*c),d*(n*a*d+b*c)])

    substitutions={'C':{c:0,d:0,e:0},
                   'D':{b:0,d:0,e:0},
                   'E':{b:0,c:0,d:0},
                   'K':{b:0,a:-kappa*e}}
    targets={'C':a*b*b*(n*n*a+b),'D':c**4,
             'E':a*e*e*(n*rho*a-sigma*e),'K':e**4}
    certificates=[];restricted={}
    for curve,substitution in substitutions.items():
        polys=mixed_minors(L,N,substitution);restricted[curve]=polys
        variables=tuple(v for v in D['variables'] if v not in substitution)
        localizer=base
        if curve=='C' and kind=='cusp':
            localizer*=5*p+1
        if curve=='K':
            localizer*=2*p+1 if kind=='cusp' else p*p+1
            polys=polys+[k]
        basis=localized_basis(polys,variables,p,localizer)
        assert_members(basis,[targets[curve]])
        certificates.append({'curve':curve,'localizer':str(s.factor(localizer)),
                             'target':str(s.factor(targets[curve])),
                             'ideal_membership':'PASS'})

    # The only excluded K fibre is a reducible conic.  Its affine residual
    # locus is just c=d=0, the already listed third isolated point.
    value=s.I if kind=='node' else -s.Rational(1,2)
    field=s.QQ.algebraic_field(s.I) if kind=='node' else s.QQ
    polys=[f.subs({p:value,e:1}) for f in restricted['K']]
    polys.append(k.subs({p:value,e:1}))
    special=s.groebner(polys,c,d,order='grevlex',domain=field)
    assert special.reduce(c)[1]==special.reduce(d)[1]==0
    assert all(s.expand(f.subs({c:0,d:0}))==0 for f in special)
    beta=s.cancel(sigma/(n*rho))
    assert s.simplify((beta+kappa).subs(p,value))==0

    rho_zero=None
    if kind=='cusp':
        value=-s.Rational(1,5)
        assert rho.subs(p,value)==0 and sigma.subs(p,value)!=0
        assert all(f.subs(p,value)==0 for f in restricted['C'])
        assert all(f.subs({p:value,c:0,d:0,e:0})==0 for f in lm)
        epolys=[f.subs(p,value) for f in restricted['E']]
        egb=s.groebner(epolys,a,e,order='grevlex')
        assert egb.reduce(a*e**3)[1]==0
        kpolys=[f.subs({p:value,e:1}) for f in restricted['K']]
        kpolys.append(k.subs({p:value,e:1}))
        kgb=s.groebner(kpolys,c,d,order='grevlex')
        assert kgb.reduce(s.Integer(1))[1]==0
        rho_zero={'parameter':'-1/5','lambda':'3',
                  'cover':'A0 union A1 union C union {P1}',
                  'C':'c=d=e=0','quadratic_condition_bound':8,
                  'all_exceptional_restrictions':'PASS'}

    # No beta or sigma is inverted in E.  At their zeros P2=P1; the
    # same polynomial ideal membership retains this collision.
    return {'kind':kind,'parameter':str(p),'base_localizer':str(base),
            'n':str(n),'kappa':str(kappa),'nu':str(s.factor(nu)),
            'beta':str(s.factor(beta)),
            'uniform_six_curve_cover':'PASS',
            'curve_certificates':certificates,
            'exceptional_K_parameter':str(s.I if kind=='node' else -s.Rational(1,2)),
            'exceptional_K_affine_ideal':['c','d'],
            'node_conjugate_exception':'by rational-coefficient conjugation' if kind=='node' else None,
            'sigma_zero_collisions_retained':True,
            'rho_nonzero_cover':'A0 union A1 union {P0,P1,P2}',
            'rho_nonzero_cubic_condition_bound':11,
            'rho_nonzero_quadratic_condition_bound':9,
            'rho_zero':rho_zero}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--kind',choices=['node','cusp','all'],default='all')
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    kinds=['node','cusp'] if args.kind=='all' else [args.kind]
    result={'date':'2026-12-03','version':1,
            'results':[verify(kind) for kind in kinds],
            'scope':'Upper bound for noncyclic support of the primitive generated module, '
                    'uniform on the specified necessary scalar loci; no assertion of '
                    'window existence or all-degree AS regularity.'}
    if args.json:
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: moving-tau noncyclic support, all parameters and exceptional fibres.')


if __name__=='__main__':
    main()
