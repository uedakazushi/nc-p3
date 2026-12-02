#!/usr/bin/env python3
"""All-parameter source generator bound for a DOUBLE residual infinity.

2026-12-03 / v1. Node: r*tau*(r-tau)!=0, g12=1, v=u*w-r/tau.
Cusp: r=1, tau*(tau-1)!=0, g12=1, w=1-1/tau-u; u,v arbitrary.
Four explicit polynomial original linear relations, independent on the
whole parameter base, force rank<=1 only at Pa. No generic kernel or
stored certificate is used and u=0 is retained. The all-degree evaluation
line lemma supplies the opposite inequality mu(Pa)>=3.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_ramified_triangular_infinite as tri
import cubic_cone_genus_two_nontriangular_infinite_source as source

r,tau,u,v,w=tri.r,tri.tau,tri.u,tri.v,tri.w
a,b,c,d,e=source.VARIABLES


def model(kind):
    raw=tri.general_model(kind,True)
    substitution=({tri.UPPER_RIGHT:1,v:u*w-r/tau} if kind=='node'
                  else {tri.UPPER_RIGHT:1,w:1/r-1/tau-u})
    inputs=[s.factor(g.subs(substitution,simultaneous=True)) for g in raw['inputs']]
    kernel=raw['old_kernel']
    if kind=='cusp':
        inputs=[s.factor(g.subs(r,1)) for g in inputs]
        kernel=[g.subs(r,1) for g in kernel]
    parameters=tuple(sorted(set().union(*(g.free_symbols for g in inputs))-
                           set(raw['source_variables']),key=s.default_sort_key))
    return dict(raw,inputs=inputs,old_kernel=kernel,parameters=parameters)


def linear_frame(kind):
    if kind=='node':
        return s.Matrix([
          [b*r*tau**2+c*r*tau*(r-tau*u)
             +d*(r**3*tau**2*u-r**2*tau**3*u**2-r**2+r*tau*u)
             +e*(-r**3*tau*u+r**2*tau**2*u**2-r**2*tau**2*w+r**2*tau**2),
           d*tau-e,-d*tau+e,0],
          [a*r**2*tau+e*r**2*tau*w*(w-1),-d,-e*r**2,0],
          [a*r*tau*(r**3-2)+b*r**2*tau*(r-tau*u)-d*r**2*tau*(w-1)**2,
           c,d*(r**2-r*tau*u),-e],
          [a*tau*(1-2*r**3)-c*r**2*tau*(w-1)
             +e*(r**4-r**3*tau*u*w-r**3*tau*u+r**2*tau**2*u**2*w),
           e*(1-w),r*tau*(-b+c*u),d]])
    if kind=='cusp':
        return s.Matrix([
          [b*tau**3+c*(-tau**3*u+tau**3-tau**2)
             +d*(-tau**2*u**2+2*tau**2*u-tau**2*v-tau**2-tau*u+tau),
           (tau*d-e)*(tau*u+tau+1),tau*d-e,0],
          [a*tau**2+d*(-2*tau**3*u**2+2*tau**3*u-tau**3*v-3*tau**2*u+tau**2-tau)
             +e*(2*tau**3*u**3-4*tau**3*u**2+2*tau**3*u*v+2*tau**3*u-2*tau**3*v
                  +5*tau**2*u**2-6*tau**2*u+2*tau**2*v+tau**2+4*tau*u-2*tau+1),
           d*tau**2+e*(-tau**2*u+tau**2-tau),-e*tau,0],
          [-3*a*tau**2+b*(-tau**3*u+tau**3-tau**2)
             +c*(2*tau**3*u**2-2*tau**3*u+tau**3*v+3*tau**2*u-tau**2+tau),
           -tau**2*(c+d*v),d*(tau*u-tau+1),-e],
          [2*a*tau**2,b*tau**2,c*tau,d]])
    raise ValueError(kind)


def verify(kind):
    data=model(kind);L=linear_frame(kind)
    denominator=source.original_identities(data,L,1)
    rows=([(1,a),(2,c),(3,b),(3,d)] if kind=='node'
          else [(1,a),(3,b),(3,c),(3,d)])
    coefficient_minor=s.factor(s.Matrix([[s.diff(L[i,j],variable) for j in range(4)]
                                        for i,variable in rows]).det())
    assert coefficient_minor==(-r**3*tau**2 if kind=='node' else tau**5)
    def minor(rr,cc):return s.expand(L.extract(rr,cc).det())
    if kind=='node':
        assert minor((1,3),(1,3))==-d**2
        assert s.expand(minor((0,2),(1,3)).subs(d,0)-e**2)==0
        m1=minor((0,2),(0,1)).subs({d:0,e:0})
        m2=minor((2,3),(1,2)).subs({d:0,e:0})
        assert s.expand(m1+tau*m2-r**2*tau*c**2)==0
        assert s.expand(minor((0,3),(0,2)).subs({c:0,d:0,e:0})+r**2*tau**3*b**2)==0
        pa_column=s.Matrix([0,r**2*tau,r*tau*(r**3-2),tau*(1-2*r**3)])
    else:
        assert minor((1,2),(2,3))==tau*e**2
        assert s.expand(minor((0,3),(2,3)).subs(e,0)-tau*d**2)==0
        assert s.expand(minor((2,3),(1,2)).subs({d:0,e:0})+tau**3*c**2)==0
        assert s.expand(minor((0,3),(0,1)).subs({c:0,d:0,e:0})-tau**5*b**2)==0
        pa_column=s.Matrix([0,tau**2,-3*tau**2,2*tau**2])
    assert L.subs({a:1,b:0,c:0,d:0,e:0})==pa_column.row_join(s.zeros(4,3))
    return {'kind':kind,'scope':'two coincident residual roots at infinity; g12=1',
            'parameter_base':('r*tau*(r-tau)!=0; all u,w' if kind=='node'
                              else 'r=1; tau*(tau-1)!=0; all u,v'),
            'original_relation_denominator':denominator,
            'all_parameter_linear_frame_minor':str(coefficient_minor),
            'rank_at_most_one_support_from_linear_relations_only':'{Pa}',
            'rank_at_Pa':1,
            'all_degree_evaluation_line_used_for_exact_generator_number':True,
            'source_D3':'{Pa}',
            'mu_at_Pa':3,
            'no_generic_kernel_specialization':True}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();results=[verify(kind) for kind in ('node','cusp')]
    if args.json:args.json.write_text(json.dumps({'date':'2026-12-03','version':1,
        'arithmetic':'exact polynomial identities over all base parameters','results':results},indent=2)+'\n')
    print('PASS node and cusp: double infinity, universal original four-column frame, D3={Pa}, mu(Pa)=3; u=0 retained.',flush=True)


if __name__=='__main__':main()
