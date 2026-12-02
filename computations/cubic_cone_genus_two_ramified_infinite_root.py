#!/usr/bin/env python3
"""Exact H5 for one infinite residual root in the ramified scalar chart.

2026-12-03 / v2.  The root infinity is (tau,[U:V]=[1:0]) on the
residual fibre, not the old-fibre attachment on the first exceptional
curve at r.  The second residual root is finite h.  Standard node/cusp
directions are kept, with finite r,tau, r*tau*(r-tau)!=0.  The ramified
pencil at r is <U^2,V^2>; joint gluing is scalar lambda.

The direct H5 identities hold before imposing the necessary residue equations
lambda^2=r/tau (node), 2*lambda=1/r-1/tau (cusp).  This file does not
assert real-window existence.  The standard constructor also verifies
the binary-root normalization identity and the critical coefficient
identities in the all-degree common-relation-zero proof.  Only Python
and SymPy are required; there are no scratch imports or cached certificates.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s

RPAR,TAU,LAM,FINITE_ROOT=s.symbols('r tau lambda h')
SOURCE_VARIABLES=s.symbols('t U V')


def model(kind='node',r=RPAR,tau=TAU,parameter=LAM,finite_root=FINITE_ROOT,
          verify=True):
    if kind not in ('node','cusp'):
        raise ValueError('kind must be node or cusp')
    r,tau,l,h=map(s.sympify,(r,tau,parameter,finite_root))
    if r==0 or tau==0 or r==tau:
        raise ValueError('This chart requires r*tau*(r-tau)!=0.')
    eps=1 if kind=='node' else 2
    target=3 if kind=='node' else 1
    t,U,V=SOURCE_VARIABLES;n=tau**eps
    gamma=1+l*t**target
    beta_1=t**eps*(t-r)
    beta_2=gamma-gamma.subs(t,r)*t**eps/r**eps
    delta_1=t**eps*(t-tau)
    delta_2=gamma-gamma.subs(t,tau)*t**eps/n
    inputs=[(tau-t)*U**2,t**eps*delta_1*V**2,t**eps*delta_2*V**2]
    inputs += [beta*U*V-h*beta.subs(t,tau)*t**(2*eps)*V**2/n**2
               for beta in (beta_1,beta_2)]
    inputs=list(map(s.factor,inputs))
    direction=1+t**3 if kind=='node' else s.Integer(1)
    old_kernel=[(t-r)*U,direction*V,t**eps*V,t**(eps+1)*V]

    raw=s.symbols('A0 A1 b0 b1 b2 b3 d0 d1 d2 d3')
    A=raw[0]+raw[1]*t
    beta=sum(raw[2+i]*t**i for i in range(4))
    delta=sum(raw[6+i]*t**i for i in range(4))
    conditions=[raw[2+target]-l*raw[2],raw[6+target]-l*raw[6],
                beta.subs(t,r),A.subs(t,tau),
                h*beta.subs(t,tau)+n*delta.subs(t,tau)]
    constraints=s.Matrix(conditions).jacobian(raw)
    columns=[0,2+eps,2+target,6+eps,6+target]
    constraint_minor=s.factor(constraints[:,columns].det())
    frame_monomials=[U**2,t**(2*eps+1)*V**2,t**eps*V**2,
                     t**(eps+1)*U*V,U*V]
    frame=s.Matrix([[s.Poly(g,t,U,V).coeff_monomial(mon) for g in inputs]
                    for mon in frame_monomials])
    frame_minor=s.factor(frame.det())
    if verify:
        assert s.factor(constraint_minor-r**eps*tau**(2*eps))==0
        assert s.factor(frame_minor-tau)==0
        for g in inputs:
            poly=s.Poly(g,t,U,V)
            coefficients=[poly.coeff_monomial(t**i*U**2) for i in range(2)]
            coefficients += [poly.coeff_monomial(t**i*U*V) for i in range(4)]
            coefficients += [poly.coeff_monomial(t**(eps+i)*V**2) for i in range(4)]
            assert (constraints*s.Matrix(coefficients)).applyfunc(s.factor).is_zero_matrix
            assert s.factor(g.subs({t:tau,U:1,V:0},simultaneous=True))==0
            assert s.factor(g.subs({t:tau,U:h,V:1},simultaneous=True))==0
        # The inverse-kernel base point at r is not an input base point.
        assert s.factor(inputs[0].subs({t:r,U:1,V:0})-(tau-r))==0
        # The full space restricts to the entire prescribed pencil at r.
        assert s.factor(inputs[1].subs(t,r)-r**(2*eps)*(r-tau)*V**2)==0
    return {'kind':kind,'r':r,'tau':tau,'parameter':l,'finite_root':h,
            'weight':eps,'source_variables':SOURCE_VARIABLES,
            'variables':s.symbols('a b c d e'),'inputs':inputs,
            'old_kernel':old_kernel,'constraints':constraints,
            'constraint_columns':columns,'constraint_minor':constraint_minor,
            'frame_monomials':frame_monomials,'frame_minor':frame_minor,
            'beta_basis':(beta_1,beta_2),'delta_vanishing_basis':(delta_1,delta_2),
            'excluded':r*tau*(r-tau)}


def standard_model(kind='node',alpha=0,multiplier=1,product=FINITE_ROOT,verify=True):
    """Necessary scalar locus, common first four inputs, binary fifth input.

    Node parameters are (r,lambda), tau=r/lambda^2.  Cusp uses r=1,
    tau=T (the symbol TAU), lambda=(T-1)/(2T).  The residual binary
    quadratic is alpha*U^2-multiplier*U*V+product*V^2.  It must be
    nonzero for this to be an H5 basis.  The original one-infinite-root
    chart is alpha=0,multiplier=1,product=h; alpha=multiplier=0 gives
    a double root at infinity when product!=0.
    """
    if kind not in ('node','cusp'):raise ValueError('kind must be node or cusp')
    alpha,m,j=map(s.sympify,(alpha,multiplier,product))
    t,U,V=SOURCE_VARIABLES
    if kind=='node':
        r=RPAR;p=LAM;l=p;tau=r/p**2;eps=1
        common=(t-r)*(t-tau)*(l*t+1/(r*tau))
        n=tau;rho=(1-l*l)*(r**3+l)/(l*r*r)
        sigma=(1-l*l)*(r**3+l**3)/(l**3*r*r)
        eta=1+l**-2;zeta=l**-2
        direction=1+t**3;excluded=r*l*(l-1)*(l+1)
    else:
        r=s.Integer(1);p=TAU;tau=p;l=(p-1)/(2*p);eps=2
        common=(t-1)*(t-p)*((3*p+1)*t+2*p)
        n=p*p;rho=(p-1)*(5*p+1);sigma=3*p*(p-1)*(p+1)
        eta=2*p;zeta=p*p
        direction=s.Integer(1);excluded=p*(p-1)
    inputs=[(tau-t)*U**2,t**(2*eps)*(t-tau)*V**2,
            common*U*V,t**eps*common*V**2,
            -alpha*n*(t-r)*U**2+m*t**eps*(t-r)*U*V
               -j*(tau-r)*t**(2*eps)*V**2/n]
    inputs=list(map(s.factor,inputs))
    a,b,c,d,e,v=s.symbols('a b c d e v');variables=(a,b,c,d,e)
    aa=alpha*a-j*b/n**2;E=e-j*b/n
    K=n*n*aa*aa-m*m*a*b-n*eta*aa*E+zeta*E*E
    ell=n*rho*aa-sigma*E;B=(2*n*aa-eta*E)*d+rho*b*E
    F=a*d*d+b*c*c;H=d*K+b*E*ell+m*b*B*v
    w=m*v-alpha*n*v*v-j/n
    normalized=b*b*d*w*w+E*b*w*(rho*b-eta*d)+E*E*(zeta*d-sigma*b)
    if verify:
        sub=dict(zip(variables,inputs))
        assert s.factor(F.subs(sub,simultaneous=True))==0
        assert s.factor(inputs[2]*t**eps*V-inputs[3]*U)==0
        assert s.factor(H.subs(sub,simultaneous=True).subs(v,U/(t**eps*V)))==0
        assert s.factor(normalized.subs(sub,simultaneous=True).subs(v,U/(t**eps*V)))==0
        assert s.cancel(s.rem(s.together(normalized-H),v*v+a/b,v))==0
        assert s.factor(inputs[4].subs(t,tau)
                   +n*(tau-r)*(alpha*U*U-m*U*V+j*V*V))==0
    return {'kind':kind,'r':r,'tau':tau,'parameter':l,'parameter_symbol':p,
            'weight':eps,'source_variables':SOURCE_VARIABLES,'variables':variables,
            'alpha':alpha,'multiplier':m,'product':j,'inputs':inputs,
            'old_kernel':[(t-r)*U,direction*V,t**eps*V,t**(eps+1)*V],
            'normalization_variable':v,'constants':tuple(map(s.factor,(n,rho,sigma,eta,zeta))),
            'F':F,'H':H,'normalization_h':normalized,'A_shifted':aa,'E_shifted':E,
            'K':K,'ell':ell,'B':B,'excluded':excluded}


def verify_leading_coefficient_obstruction(kind):
    """Exact coefficient identities used by the proof for arbitrary degree."""
    m,j=s.symbols('m j')
    data=standard_model(kind,multiplier=m,product=j,verify=False)
    t,U,V=data['source_variables'];r=data['r'];tau=data['tau'];eps=data['weight']
    n,rho,sigma,eta,zeta=data['constants']
    common=s.cancel(data['inputs'][2]/(U*V))
    candidate=s.Poly(s.cancel((t-r)*common/(t-tau)),t)
    if kind=='node':
        assert s.factor(candidate.coeff_monomial(t**3)-LAM)==0
        assert s.factor(candidate.coeff_monomial(1)-LAM**2)==0
        obstruction=LAM*(1-LAM)
    else:
        assert s.factor(candidate.coeff_monomial(t)-(1-TAU))==0
        obstruction=1-TAU
    # The only other contribution to the next-to-highest U coefficient
    # gives y*m*n*(tau-r)^2 at t=tau; hence y*m=0, also when m=0.
    assert s.factor((m*t**eps*(t-r)**2).subs(t,tau)-m*n*(tau-r)**2)==0
    double=standard_model(kind,multiplier=0,product=1,verify=False)
    z,w=s.symbols('z w')
    local=[s.factor(g.subs({t:tau+z,U:1,V:w},simultaneous=True))
           for g in double['inputs']]
    assert s.factor(local[0]+z)==0
    unit=s.cancel(local[4]/w**2)
    assert s.factor(unit.subs(z,0)+n*(tau-r))==0
    assert all(s.rem(s.Poly(g.subs(z,0),w),s.Poly(w*w,w)).is_zero for g in local)
    return {'critical_direction_coefficient':str(obstruction),
            'node_top_vs_constant_or_cusp_linear_coefficient':'PASS',
            'tau_evaluation_forces_y_times_m_zero':'PASS',
            'double_infinite_local_ideal':'(z,w^2)',
            'double_infinite_w_squared_unit_at_origin':str(s.factor(-n*(tau-r))),
            'scope':'Coefficient identities supporting the written all-degree proof; no finite-degree extrapolation.'}


def verify():
    results=[]
    alpha=s.symbols('alpha',nonzero=True)
    t,U,V=SOURCE_VARIABLES
    for kind in ('node','cusp'):
        data=model(kind)
        changed=model(kind,finite_root=FINITE_ROOT/alpha,verify=False)
        # U=alpha*U' fixes infinity and the standard ramified pencil.
        # It scales the old-kernel first vector by alpha and conjugates
        # scalar gluing by diag(alpha,1), hence leaves lambda unchanged.
        for old,new,weight in zip(data['inputs'],changed['inputs'],(2,0,0,1,1)):
            assert s.factor(old.subs(U,alpha*U)-alpha**weight*new)==0
        binary=standard_model(kind,*s.symbols('alpha m j'))
        standardized=standard_model(kind,verify=False)
        if kind=='node':
            original=model(kind,tau=RPAR/LAM**2,verify=False)
            P=LAM**3-(LAM**2+1)*RPAR**3;k=LAM*RPAR**2
            a,b,c,d,e=original['inputs']
            adapted=[a,b,(P*d+k*e)/k,(P*b+k*c)/k,d]
        else:
            original=model(kind,r=1,parameter=(TAU-1)/(2*TAU),verify=False)
            P=3*TAU+1;k=2*TAU**2
            a,b,c,d,e=original['inputs']
            adapted=[a,b,P*d+k*e,P*b+k*c,d]
        assert all(s.factor(g-f)==0 for g,f in zip(adapted,standardized['inputs']))
        results.append({'kind':kind,'input_dimension':5,
                        'constraint_columns':data['constraint_columns'],
                        'constraint_minor':str(data['constraint_minor']),
                        'frame_minor':str(data['frame_minor']),
                        'original_conditions_and_both_root_values':'PASS',
                        'inverse_kernel_base_point_not_an_input_base_point':'PASS',
                        'full_ramified_pencil_at_r':'PASS',
                        'standard_first_four_inputs_and_binary_normalization_identity':'PASS',
                        'all_degree_proof_coefficient_checks':verify_leading_coefficient_obstruction(kind),
                        'finite_root_scaling_identity':'PASS'})
    return {'date':'2026-12-03','version':2,
            'domain':'finite r,tau,h; r*tau*(r-tau)!=0; roots infinity,h',
            'necessary_scalar_equations':{'node':'lambda^2=r/tau',
                                         'cusp':'2*lambda=1/r-1/tau'},
            'finite_root_charts':['h=0','h=1 via U=h*U_new when h!=0'],
            'normalization_scope':'Coverage under the explicit scaling subgroup; no full-isomorphism assertion.',
            'results':results,
            'limits':'Exact H5, binary normalization identities and coefficient checks. The all-degree common-zero and real-window exclusion arguments are in the manuscript; no AS existence or formal-proof assertion.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: one infinite residual root, exact node/cusp H5 and two finite-root scaling charts.')


if __name__=='__main__':main()
