#!/usr/bin/env python3
"""Original exceptional line and two-quadric charts for the satellite H6.

2026-12-03 / v1.  Checks local jets at the negative-section centre and
the full open/boundary identities for the two quadratic intersections.
Finite projection exclusions use the separately proved general lemmas.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_cusp_double_joint_satellite_two_six as source
from verify_cubic_cone_genus_two_cusp_double_joint_satellite_two_six import quadrics


def verify():
    x,w,z,s=sp.symbols('x w z s')
    t,U,V,r,c=source.t,source.U,source.V,source.rho,source.c
    A,B,C,D,E,F=source.Y
    result={}
    for chart in ('linear','square'):
        data=source.model(chart)
        local=[]
        for f in data['inputs']:
            cf=source.parent.coefficients(f)
            h=(sum(cf[i]*s**(1-i) for i in range(2))
               +sum(cf[2+i]*s**(3-i) for i in range(4))*w
               +sum(cf[6+i]*s**(5-i) for i in range(6))*w*w)
            local.append(sp.expand(h.subs(s,r+x)))
        Pa=sp.Matrix([1,0,0,0,0,0])
        Q=(sp.Matrix([0,r*r,2*r,1,0,0]) if chart=='linear'
           else sp.Matrix([0,0,-r**3,r*r,r,1]))
        if chart=='linear':
            initial=sp.Matrix([sum(coef*x**m[0]*w**m[1]
                for m,coef in sp.Poly(f,x,w).terms() if sum(m)==1) for f in local])
            source.zero(initial-x*Pa-w*Q)
            weak=sp.Matrix([sp.cancel(f.subs(x,w*z)/w) for f in local])
        else:
            source.zero(local[0]-x*(1-(r+x)**2*w)**2)
            source.zero(local[-1]-w*w)
            weak=sp.Matrix([sp.cancel(f.subs(x,w*w*z)/(w*w)) for f in local])
        source.zero(weak.subs(w,0)-z*Pa-Q)
        qs=quadrics(chart)
        for q in qs:
            source.zero(q.subs(dict(zip(source.Y,list(z*Pa+Q))),simultaneous=True))
        if chart=='linear':
            cvalue=sp.solve(qs[1],C)[0]
            avalue=sp.solve(qs[0].subs(C,cvalue),A)[0]
            source.zero(qs[1].subs(C,cvalue))
            source.zero(qs[0].subs({C:cvalue,A:avalue},simultaneous=True))
            source.zero(qs[1].subs(F,0)-E*(E-2*D))
            source.zero(qs[0].subs({F:0,E:0,D:0})+C*C)
            J=sp.Matrix(qs).jacobian(source.Y)
            source.zero(J[:,[1,4]].det().subs({F:0,E:0})+6*D*D)
            source.zero(J[:,[1,4]].det().subs({F:0,E:2*D})+2*D*D)
            source.zero(J[1,:].subs({C:0,D:0,E:0,F:0}))
            hessian_minor=sp.factor(sp.hessian(qs[1],[C,D,E,F]).det())
            assert hessian_minor.is_number and hessian_minor!=0
            singular_locus='C=D=E=F=0 (a line); normal integral complete intersection'
            open_coordinates=['B/F','D/F','E/F']
            boundary='F=0: E=0 or E=2D; D=0 forces C=0'
        else:
            dvalue=E*E/F
            bvalue=sp.solve(qs[0].subs(D,dvalue),B)[0]
            source.zero(qs[1].subs(D,dvalue))
            source.zero(qs[0].subs({D:dvalue,B:bvalue},simultaneous=True))
            source.zero(qs[1].subs(F,0)+E*E)
            source.zero(qs[0].subs({E:0,F:0})+D*D)
            J=sp.Matrix(qs).jacobian(source.Y)
            source.zero(J[1,:].subs({D:0,E:0,F:0}))
            hessian_minor=sp.factor(sp.hessian(qs[1],[D,E,F]).det())
            assert hessian_minor.is_number and hessian_minor!=0
            singular_locus='D=E=F=0 (a plane); integral but not normal'
            open_coordinates=['A/F','C/F','E/F']
            boundary='F=0 implies E=D=0 on reduced support'
        result[chart]=dict(original_exceptional_line_verified=True,
            endpoints=[list(map(str,Pa)),list(map(str,Q))],
            original_terminal_value='z*Pa+Qrho',F_nonzero_chart_is_affine_three_space=True,
            open_coordinates=open_coordinates,boundary=boundary,
            irreducible_second_quadric_constant_hessian_minor=str(hessian_minor),
            singular_locus=singular_locus,
            threefold_integrality_uses='complete intersection is unmixed; boundary dimension at most two',
            center_exclusions='rank<=1 restriction, or rank2 with a singular common root')
        print('satellite H6 '+chart+': original exceptional line, quadratic open and complete boundary PASS',flush=True)
    result['nonmonic_actual_window_necessity']='independent terminal A,B and (rho+r)A+hB=0 force h=0,r=-rho'
    result['remaining_centers']='rank2 restriction and center disjoint from Y or meeting one smooth point'
    result['all_centers_excluded']=False
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
