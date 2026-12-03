#!/usr/bin/env python3
"""Full unknown-section descent at the n0=2 satellite cusp.

2026-12-03 / v1.  The unknown section has its terminal values A=B=0
after subtracting actual input sections.  All remaining third-jet
coefficients are independent until the two gap conditions are imposed.
The global graph identification and S2 extension are proved in TeX.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import verify_cubic_cone_genus_two_cusp_double_joint_satellite_two as source


def verify():
    a,p=source.a,source.p
    t,U=source.t,source.U
    w,z,z0,z2,z3,D,xi,E,T=sp.symbols('w z z0 z2 z3 D xi E T')
    # A=B=0, but D, A1=xi, F2(a)=E and B2=T are unrestricted.
    raw=t*(D*(U-a)+xi*(U-a)**2)+t*t*(E+T*(U-a))
    weak=sp.cancel(raw.subs({t:w*w*z,U:a+w},simultaneous=True)/w**2)
    source.zero(weak-(w*z*D+w*w*(z*xi+z*z*E)+w**3*z*z*T))
    z1=z0*(p*z0-1/a)
    zseries=z0+z1*w+z2*w*w+z3*w**3
    g1=p*z0
    g2,g3=sp.symbols('g2 g3')
    inverse_g=[1,-g1,g1*g1-g2,-g1**3+2*g1*g2-g3]
    values=[sp.expand(weak.subs(z,zseries)).coeff(w,i) for i in range(4)]
    ratio=[sp.expand(sum(values[j]*inverse_g[i-j] for j in range(i+1)))
           for i in range(4)]
    source.zero(ratio[1]-z0*D)
    gap=sp.expand((ratio[3]-(1/a+z1/z0)*ratio[2]).subs(D,0))
    expected=-z0*xi/a+z0*z0*(T-p*xi-2*E/a)
    source.zero(gap-expected)
    source.zero(sp.Poly(gap,z0).coeff_monomial(z0)+xi/a)
    source.zero(sp.Poly(gap,z0).coeff_monomial(z0*z0)-(T-p*xi-2*E/a))
    source.zero(gap.subs({xi:0,T:2*E/a},simultaneous=True))
    old_t=w*w*zseries
    old_u=(a+w)*old_t
    source.zero(sp.expand(old_u).coeff(w,2)-a*z0)
    source.zero(sp.expand(old_u).coeff(w,3)-(z0+a*z1))
    source.zero(sp.expand(old_t**2-old_u**2/a**2).coeff(w,5)+2*z0*z0/a)
    print('satellite n0=2: full unknown-section first/third gaps and converse PASS',flush=True)
    return dict(
        terminal_values_removed_by_actual_inputs=['A','B'],
        unrestricted_residual_coefficients=['D','A1','F2(a)','B2'],
        first_gap='z0*D',
        third_gap='-z0*A1/a+z0^2*(B2-p*A1-2*F2(a)/a)',
        recovered_conditions=['D=0','A1=0','B2=2*F2(a)/a'],
        no_inversion_of_joint_coefficient=True,
        old_kernel_order_two='a*z0',
        old_kernel_order_five='-2*z0^2/a',
        conditional_End_H6_and_global_S2='geometric proof in the accompanying section',
        actual_window_existence_or_exclusion_claimed=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
