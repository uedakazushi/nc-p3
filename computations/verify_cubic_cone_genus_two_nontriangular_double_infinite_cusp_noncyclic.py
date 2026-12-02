#!/usr/bin/env python3
"""All-parameter noncyclic support for the nontriangular double-infinity cusp.

2026-12-03 / v1.  r=1, tau*(tau-1)!=0, all u,v, g12=1.
Rebuild the ORIGINAL degree-two relation operator.  Polynomial witnesses
on v!=0 and a separately rebuilt frame on v=0 cover the whole base.
No stored matrix, pickle, or generic-kernel specialization is used.
Only necessary rank conditions from genuine original relations are used.
"""
from __future__ import annotations
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
import cubic_cone_genus_two_nontriangular_infinite_source as source
import verify_cubic_cone_genus_two_nontriangular_double_infinite_source as dm

a,b,c,d,e=source.VARIABLES
tau,u,v=dm.tau,dm.u,dm.v


def zero(expr):
    assert s.cancel(expr)==0, s.factor(expr)


def original_quadratic_frame(v_zero=False):
    raw=dm.model('cusp')
    data=(dict(raw,inputs=[s.factor(f.subs(v,0)) for f in raw['inputs']],
               parameters=(tau,u)) if v_zero else raw)
    variables=data['source_variables']; parameters=data['parameters']
    polynomials=[s.Poly(f,*variables) for f in data['inputs']]
    denominator=s.lcm([s.denom(c) for f in polynomials for c in f.coeffs()])
    assert source.unit_on_chart(denominator,'cusp')
    ground=s.QQ.poly_ring(*parameters)
    polynomials=[s.Poly(s.expand(denominator*f.as_expr()),*variables,domain=ground)
                 for f in polynomials]
    kernel=[s.Poly(f,*variables,domain=ground) for f in data['old_kernel']]
    powers=list(combinations_with_replacement(range(5),2))
    products=[k*polynomials[i]*polynomials[j]
              for k in kernel for i,j in powers]
    monomials=sorted(set().union(*(f.monoms() for f in products)))
    operator=s.Matrix([[f.coeff_monomial(m) for f in products] for m in monomials])
    certificate={}
    frame=polynomial_kernel(operator,parameters,certificate=certificate,
                            row_priority=[m[1] for m in monomials])
    assert operator.shape==(48,60) and frame.shape==(24,60)
    assert certificate['rank']==36
    zero(certificate['determinant']-(2*tau**160 if v_zero else -4*tau**160*v**3))
    assert (operator*frame.T).applyfunc(s.expand)==s.zeros(48,24)
    quadratic=s.Matrix(4,24,lambda i,j:sum(
        frame[j,15*i+k]*s.prod(source.VARIABLES[z] for z in ids)
        for k,ids in enumerate(powers)))
    linear=dm.linear_frame('cusp')
    if v_zero:linear=linear.subs(v,0)
    source.original_identities(data,linear,1)
    source.original_identities(data,quadratic,2)
    # A global original witness whose Schur remainder fixes d on e=1.
    if not v_zero:assert quadratic[:,12]==s.Matrix([0,-e**2,d**2,0])
    return linear.row_join(quadratic),certificate


def schur(T,substitution,rows,columns,expected_determinant):
    M=T.subs(substitution,simultaneous=True)
    P=M.extract(rows,columns)
    zero(P.det()-expected_determinant)
    remaining=[i for i in range(4) if i not in rows]
    return (M.extract(remaining,range(M.cols))-
            M.extract(remaining,columns)*P.inv()*M.extract(rows,range(M.cols)))


def verify():
    generic,cert_generic=original_quadratic_frame(False)
    E=schur(generic,{e:1},[1,2],[2,3],tau)
    zero(E[0,16]+(d*tau-1)/tau)
    zero(E[1,16].subs(d,1/tau)+(c*tau**2+u-1)/tau**2)
    zero(E[1,1].subs({d:1/tau,c:(1-u)/tau**2},simultaneous=True)-
         (b*tau**2-v))
    point_sub={d:1/tau,c:(1-u)/tau**2,b:v/tau**2}
    zero(E[1,0].subs(point_sub,simultaneous=True)-
         a*(tau-1)**2*(2*tau+1)/tau)
    zero(E[1,15].subs(point_sub,simultaneous=True)-
         a*v*(tau-1)**2*(tau*u+tau+2))
    zero(E[1,7].subs(point_sub,simultaneous=True)-
         a*tau*v*(tau-1)**2*(tau*u**2+tau*v-tau+2*u-2))
    # When tau=-1/2, the penultimate expression first forces u=3 if a*v!=0.
    zero((tau*u+tau+2).subs(tau,-s.Rational(1,2))-(3-u)/2)
    zero((tau*u**2+tau*v-tau+2*u-2).subs({tau:-s.Rational(1,2),u:3})+v/2)

    E=schur(generic,{e:0,d:1},[0,3],[2,3],tau)
    zero(E[0,1]-tau**2)  # Already an original linear relation.
    E=schur(generic,{e:0,d:0,c:1},[2,3],[1,2],-tau**3)
    zero(E[0,10]-tau**6*v**2)
    E=schur(generic,{e:0,d:0,c:0,b:1},[0,3],[0,1],tau**5)
    zero(E[1,10]-a*tau**5*v**2)

    specialized,cert_zero=original_quadratic_frame(True)
    E=schur(specialized,{e:1},[1,2],[2,3],tau)
    zero(E[1,13].subs({b:0,c:(1-u)/tau**2,d:1/tau},simultaneous=True)-
         a*(tau-1)**2/tau)
    E=schur(specialized,{e:0,d:0,c:1},[2,3],[1,2],-tau**3)
    zero(E[0,9]-tau**4)
    E=schur(specialized,{e:0,d:0,c:0,b:1},[0,3],[0,1],tau**5)
    zero(E[1,9]-a*tau**3)

    def summary(cert):
        return {'rank':cert['rank'],'minor':str(cert['determinant']),
                'free_columns':cert['free_columns'],
                'free_coordinates':[str(x) for x in cert['free_coordinates']]}
    return {'date':'2026-12-03','version':1,
            'parameter_base':'r=1; tau*(tau-1)!=0; all u,v; g12=1',
            'arithmetic':'exact polynomial identities in original source coordinates',
            'generic_original_frame':summary(cert_generic),
            'v_zero_original_frame':summary(cert_zero),
            'projective_charts':['e=1','e=0,d=1','e=d=0,c=1','e=d=c=0,b=1','Pa'],
            'source_D2_contained_in':['[1:0:0:0:0]',
                '[0:v/tau^2:(1-u)/tau^2:1/tau:1]','[0:1:0:0:0]'],
            'source_D2_number_bound':3,
            'boundary_tau_minus_half_and_v_zero_retained':True,
            'full_kernel_specialization_not_assumed':True,
            'all_centres_exclusion_uses_universal_smooth_quartics_and_finite_window_CB':True}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:args.json.write_text(json.dumps(result,indent=2)+'\n')
    print('PASS double-infinity cusp: all tau*(tau-1)!=0 and all u,v; '
          'original D2 contained in Pa,Q1,Qb; v=0 rebuilt directly.',flush=True)


if __name__=='__main__':main()
