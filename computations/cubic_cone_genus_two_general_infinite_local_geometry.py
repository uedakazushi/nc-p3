#!/usr/bin/env python3
"""Exact local ingredients at Pa for a nontriangular infinite residual root.

2026-12-03 / v2.  All gluing coefficients and h are retained; g12=1.
The geometric multiplicity-four statement is conditional on an actual
window, hence on the established birational H5 image/resolution theorem.
This script checks the primitive frames, local leading coefficients and
intersection arithmetic used in that proof; it does not infer geometry
from numerical samples or claim that the tangent cone is reduced.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_triangular_infinite import (
    general_model,primitive_coefficients,r,tau,u,v,w,h,t,U,V,UPPER_RIGHT)


def zcheck(x):
    assert s.factor(x)==0,s.factor(x)


def adapted_model(kind='node',double=False):
    raw=general_model(kind,double)
    eps=raw['weight'];nu=3 if kind=='node' else 1
    betas=[(t-r)*(t-tau)*t**i for i in range(2)] if double else [(t-r)*t**i for i in range(3)]
    sections=[];deltas=[]
    for beta in betas:
        p=s.Poly(beta,t)
        d0=p.coeff_monomial(t**nu)-u*p.coeff_monomial(1)
        dnu=v*p.coeff_monomial(1)+w*d0
        delta=d0+dnu*t**nu
        if not double:
            delta-=(h*beta.subs(t,tau)/tau**eps+d0+dnu*tau**nu)*t**eps/tau**eps
        deltas.append(s.factor(delta))
        sections.append(s.factor(beta*U*V+t**eps*delta*V**2))
    pure=[t**(2*eps)*V**2,t**(2*eps+1)*V**2] if double else [t**(2*eps)*(t-tau)*V**2]
    inputs=[(tau-t)*U**2]+sections+pure
    constraints=raw['constraints'].subs(UPPER_RIGHT,1)
    frame=s.Matrix.hstack(*(primitive_coefficients(f,eps) for f in inputs))
    assert (constraints*frame).applyfunc(s.factor).is_zero_matrix
    selected=[1,4,5,6+eps,7+eps] if double else [1,3,4,5,7+eps]
    zcheck(frame[selected,:].det()+1)
    return dict(raw,inputs=inputs,betas=betas,deltas=deltas,pure=pure,
                primitive_frame=frame,frame_rows=selected,frame_minor=-1)


def verify_one(kind,double):
    data=adapted_model(kind,double)
    eps=data['weight'];x,z,q=s.symbols('x z q')
    f=data['inputs'][1:]
    # At (r,infinity), the point ideal on F2 is (xz,z^2).
    # All beta terms have an x factor, and explicit input witnesses have
    # beta'(r) a unit and a pure z^2 coefficient a unit.
    for section in f:
        p=s.Poly(section.subs({t:r+x,U:1,V:z},simultaneous=True),z)
        zcheck(p.nth(0))
        zcheck(p.nth(1).subs(x,0))
    derivative=s.factor(s.diff(data['betas'][0],t).subs(t,r))
    expected_derivative=r-tau if double else s.Integer(1)
    zcheck(derivative-expected_derivative)
    pure_coefficient=s.factor((data['pure'][0]/V**2).subs(t,r))
    expected_pure=r**(2*eps) if double else r**(2*eps)*(r-tau)
    zcheck(pure_coefficient-expected_pure)

    # The two pure coefficient evaluations are independent at r,tau in
    # the double-root case; they control the two outer tangent lines.
    if double:
        pure_eval=s.Matrix([[s.factor((g/V**2).subs(t,p)) for g in data['pure']]
                            for p in (r,tau)])
        zcheck(pure_eval.det()-r**(2*eps)*tau**(2*eps)*(tau-r))
        beta_jet=s.Matrix([[s.diff(b,t).subs(t,p) for b in data['betas']]
                           for p in (r,tau)])
        zcheck(beta_jet.det()+(tau-r)**3)
        # First blowup z=x*q at the infinite residual root.  The common
        # input base factor is x, and the remaining Pa ideal is (x*q).
        for section in f:
            transformed=s.cancel(section.subs({t:tau+x,U:1,V:x*q},simultaneous=True)/x)
            assert s.denom(s.cancel(transformed/(x*q))).free_symbols.isdisjoint({x,q})
        at_tau=s.Matrix([[s.diff(b,t).subs(t,tau) for b in data['betas']]+[0,0],
                          [tau**eps*d.subs(t,tau) for d in data['deltas']]
                          +[tau**(2*eps),tau**(2*eps+1)]])
        zcheck(at_tau[:,[0,2]].det()-(tau-r)*tau**(2*eps))
        intersection=s.Matrix([[-4,1,1],[1,-1,0],[1,0,-2]])
        multiplicities=s.Matrix([1,2,1])
        degrees=-(intersection*multiplicities)
        assert list(degrees)==[1,1,1]
        tangent_cycle='one connecting line + one outer line + twice the other outer line'
    else:
        # After the simple base blowup, the Pa ideal is the strict
        # negative-section parameter q; beta(tau) is uniformly nonzero.
        for section in f:
            transformed=s.cancel(section.subs({t:tau+x,U:1,V:x*q},simultaneous=True)/x)
            assert s.denom(s.cancel(transformed/q)).free_symbols.isdisjoint({x,q})
        zcheck(data['betas'][0].subs(t,tau)-(tau-r))
        intersection=s.Matrix([[-4,1],[1,-1]])
        multiplicities=s.Matrix([1,2])
        degrees=-(intersection*multiplicities)
        assert list(degrees)==[2,1]
        tangent_cycle='smooth plane conic + twice a line outside its plane'
    mult=-(multiplicities.T*intersection*multiplicities)[0]
    assert mult==4
    return {'kind':kind,'double_infinite_root':double,
            'all_gluing_parameters_retained':True,'finite_other_root_retained':not double,
            'primitive_frame_rows':data['frame_rows'],'primitive_frame_minor':'-1',
            'beta_derivative_at_r':str(derivative),'pure_coefficient_at_r':str(pure_coefficient),
            'point_ideal_near_r':'z*(t-r,z)',
            'exceptional_multiplicities':list(map(int,multiplicities)),
            'exceptional_direction_degrees':list(map(int,degrees)),
            'negative_exceptional_square':int(mult),
            'conditional_tangent_cycle':tangent_cycle}


def inner_projection_quadratics(kind):
    """Finite-other-root chart: two quadratic equations for t or 1/t."""
    data=adapted_model(kind,False)
    b0,b1,b2,p,z=s.symbols('b0 b1 b2 p z')
    if kind=='node':
        alpha=u*r/tau+h*(tau-r)/tau**2
        Q0=r**2*p/tau*z**2-(b0-r**2*p)*z+b1-alpha*p
        Q1=(b1+w*p)*z**2-(b2-w*tau*p-h*(tau-r)*p/tau)*z-p/tau
        joint_sub={v:u*w-r/tau}
        parameter=t
        expected=b1**2*(b1**2-b0*b2)
    else:
        ww=1/r-1/tau-u
        K=r/tau**2+ww*r/tau-h*(tau-r)/tau**3
        E=(1+u*r)/tau**2+(-v*r+ww*(1+u*r))/tau+h*(tau-r)/tau**4
        Q0=r*p/tau*z**2+(b2+K*p)*z-b1
        Q1=(b2+(K-2/tau)*p)*z**2-E*p*z-b0
        joint_sub={w:ww}
        parameter=1/t
        expected=b2**2*(b1**2-b0*b2)
    inputs=[s.factor(f.subs(joint_sub,simultaneous=True)) for f in data['inputs']]
    source=dict(zip((b0,b1,b2,p),inputs[1:]))
    source[z]=parameter
    zcheck(Q0.subs(source,simultaneous=True))
    zcheck(Q1.subs(source,simultaneous=True))
    resultant=s.resultant(Q0,Q1,z)
    zcheck(resultant.subs(p,0)-expected)
    return {'kind':kind,'common_root':str(parameter),
            'quadratic_0':str(Q0),'quadratic_1':str(Q1),
            'original_substitution_identities':'PASS',
            'quartic_resultant_p_zero':str(expected),
            'resultant_nonzero_for_all_parameters':True,
            'scope':'A uniform quartic input relation independent of a; no assertion of irreducibility or full noncyclic support.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    result={'date':'2026-12-03','version':2,
            'domain':'r*tau*(r-tau)!=0; g12=1; no matrix coefficient or h is inverted',
            'charts':[verify_one(kind,double) for kind in ('node','cusp') for double in (False,True)],
            'finite_other_root_inner_projection':[inner_projection_quadratics(kind) for kind in ('node','cusp')]}
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all four nontriangular infinite-root local frames and exceptional-cycle checks.')


if __name__=='__main__':main()
