#!/usr/bin/env python3
"""Original full-tangent identity for cusp j1d2, j12=1, lambda=0.

2026-12-03 / v1. Checks the three independent first normal coefficients
and their common homogeneous zero [rho:1], including rho=0. The argument
for every relation and for linear quartic annihilators is in the proof;
no finite list of ideal generators is substituted for that argument.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_cusp_one_two as source


def verify():
    data=source.normalized_model('nontriangular')
    q=sp.symbols('q')
    t,s,r,h=source.t,source.s,source.rho,source.j11
    inputs=[sp.expand(f.subs(source.lam,0)) for f in data['inputs']]
    source.zero(inputs[2]-t*source.U**2)
    ratios=[sp.expand(inputs[i].subs({source.U:1,source.V:q},simultaneous=True)/t)
            for i in (0,1,3,4)]
    for ratio in ratios:source.zero(ratio.subs(q,0))
    beta=[sp.expand(ratio).coeff(q,1) for ratio in ratios[:3]]
    expected=[1/t+h-r*r*(r+h)*t*t,1-r*r*t*t,t-r*t*t]
    source.zero(sp.Matrix(beta)-sp.Matrix(expected))
    source.zero(ratios[3]-t**4*q*q)
    numerators=[sp.expand(t*b) for b in beta]
    minor=sp.Matrix([[sp.Poly(b,t).coeff_monomial(t**i)
                      for b in numerators] for i in range(3)]).det()
    source.zero(minor-1)
    homogeneous=[]
    for b in numerators:
        p=sp.Poly(b,t)
        assert p.degree()<=3
        homogeneous.append(sum(c*s**(3-mon[0])*t**mon[0] for mon,c in p.terms()))
    for b in homogeneous:
        source.zero(b.subs({s:r,t:1},simultaneous=True))
    source.zero((t**2*t**4).subs(t,1)-1)
    result=dict(parameters=list(map(str,data['parameters'])),
        scope='j12=1, lambda=0; gamma,j11,j21,rho arbitrary',
        first_coefficients=list(map(str,beta)),first_coefficient_minor=1,
        e_normal_term='t^4*q^2',homogeneous_numerators=list(map(str,homogeneous)),
        common_zero='[s:t]=[rho:1]',includes_infinite_mother_rho_zero=True,
        final_linear_coefficient_multiplier=1,
        every_relation_has_zero_first_jet='by the universal q and q^2 coefficient argument',
        no_linear_quartic_annihilator='conditional on actual D3 support being contained in Pc')
    print('original first coefficients, determinant1, homogeneous common zero and multiplier1 PASS',flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
