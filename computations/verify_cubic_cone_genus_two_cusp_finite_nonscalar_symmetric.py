#!/usr/bin/env python3
"""Cusp symmetric finite roots: complete support bounds and closed quartics.

2026-12-03 / v1.  The original model has r=g12=1, m=0, with
tau*(tau-1) invertible.  All finite roots, including n=0, remain.
Original complete R1/R2 frames force a=n/tau^4,b=0 on e=1.
For P!=0 the full projective noncyclic support has at most five points.
For P=0 it is exactly two fixed points and one or two projective lines.
The original scalar quartic operator has generic ranks 63 and 61 on
integral parameter bases covering the latter loci, hence all-fibre
kernel lower bounds 7 and 9.  Specialized basis independence is NOT used.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_finite_nonscalar as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint
from verify_cubic_cone_genus_two_cusp_finite_nonscalar_frames import construct_frames


def verify_support(data,results):
    T,u,v,m,n=source.tau,source.u,source.v,source.m,source.n
    a,b,c,d,e=data['variables']
    def eq(left,right=0):assert s.cancel(left-right)==0,(left,right)
    full=results[1]['N'].row_join(results[2]['N'])
    M=full.subs({e:1,m:0},simultaneous=True)
    E=M+M[:,3]*M[1,:]/T
    # If q=L2-T*L1 is nonzero, rank E<=1 forces its top row zero.
    # Two linear entries solve c,d by actual chart units.
    eq(s.diff(E[0,1],d),-T**5*(T-1));eq(s.diff(E[0,1],c),0)
    d_value=s.cancel(-E[0,1].subs(d,0)/(-T**5*(T-1)))
    after_d=s.cancel(E[0,0].subs(d,d_value))
    eq(s.diff(after_d,c),T**3)
    c_value=s.cancel(-after_d.subs(c,0)/T**3)
    A=a*T**4-b*T**5-n
    F=2*A-b*T**4;G=(2*T+1)*A-b*T**5
    eq(E[0,21].subs({c:c_value,d:d_value},simultaneous=True),F/T**2)
    eq(E[0,24].subs({c:c_value,d:d_value},simultaneous=True),(T-1)*G/T)
    eq(G-(2*T+1)*F/2,b*T**4/2)
    # Therefore b=A=0, contradicting q!=0; hence the whole support
    # lies on a=n/T^4,b=0, without any localization in n or P.
    N,x,y,z,P=s.symbols('N x y z P')
    w=1-1/T-u;delta=u-w
    p=(N+v)**2+N*delta**2
    cp=(-n*u+3*n+T**4*u*v+T**4*v+T**3*v)/T**5
    dp=-(n+2*T**4*u**2+2*T**4*u+T**4*v+3*T**3*u+T**3+T**2)/T**5
    linear=results[1]['N'].subs({e:1,m:0,a:N,b:0,n:T**4*N},simultaneous=True)
    linear=linear.subs({c:cp.subs(n,T**4*N)+x/T,
                       d:dp.subs(n,T**4*N)+y/T},simultaneous=True)
    schur=linear+linear[:,3]*linear[1,:]/T
    two=schur.extract([0,2,3],[0,1])*s.diag(1/T**2,1/(T**4*(T-1)))
    B=2*u+1/T
    row_change=s.eye(3);row_change[2,0]=-(N+v);row_change[2,1]=B
    canonical=s.Matrix([[x+w*y,-y],[P+w*x-N*y,-x],
             [(B+2)*P-2*(N*u+v*w)*y,-P+2*(N+v)*y]])
    assert (row_change*two-canonical.subs(P,p)).applyfunc(s.cancel).is_zero_matrix
    eq(canonical[:2,:].det(),-(x**2+N*y**2-P*y))
    K=3*u+1+2/T
    cubic=z**3-K*z**2-(N+2*v)*z-N*(3-u)
    den=z**2+N
    parametrized=canonical.subs({x:P*z/den,y:P/den},simultaneous=True)
    eq(parametrized[2,0]+(z+w)*parametrized[2,1],-P*cubic/den)
    # At P=0 all nonzero points have y!=0 and satisfy the two slope
    # equations z^2+N=0, (N+v)z-N*delta=0.
    zero_param=canonical.subs({P:0,x:z*y},simultaneous=True)
    eq(zero_param[2,0]+(z+w)*zero_param[2,1],2*y*((N+v)*z-N*delta))
    # Boundary accounting for P!=0. The only potential e=0 additions
    # solve c^2+N=0,cJ(c)=0. For N!=0 the resultant forbids them.
    J=z**2-delta*z-v
    eq(s.resultant(z**2+N,J,z),p)
    eq(cubic.subs(N,0),z*(z**2-K*z-2*v))
    # Check ALL original quadratic columns on the entire P=0 line
    # parametrization N=-z^2,v=z^2-delta*z. No division by z or y.
    substitution={n:-T**4*z**2,v:z**2-delta*z,m:0,e:1,a:-z**2,b:0}
    line=full.subs(substitution,simultaneous=True)
    line=line.subs({c:cp.subs(substitution,simultaneous=True)+z*y/T,
                   d:dp.subs(substitution,simultaneous=True)+y/T},simultaneous=True)
    line=line.applyfunc(s.cancel)
    remainder=(line+line[:,3]*line[1,:]/T).applyfunc(s.cancel)
    eq(remainder[0,1],-T**4*(T-1)*y)
    assert remainder.subs(y,0).applyfunc(s.cancel).is_zero_matrix
    for j in range(28):
        for i in (2,3):
            eq(remainder[0,1]*remainder[i,j]-remainder[i,1]*remainder[0,j])
    # The line's infinity point agrees with the e=0 boundary formula.
    eq((z**2+N).subs(N,-z**2))
    eq(J.subs(v,z**2-delta*z))
    return dict(m=0,e_one_forced_plane=['a=n/tau^4','b=0'],
       normalized_parameters=dict(N='n/tau^4',delta='u-w',p='(N+v)^2+N*(u-w)^2'),
       p_nonzero_e_one_upper_bound=3,
       p_nonzero_total_projective_support_upper_bound=5,
       p_nonzero_N_zero_e_one_upper_bound=2,
       p_zero_support='two fixed points plus one or two projective lines through the unique D3 point',
       p_zero_line_slope_equations=['z^2+N=0','(N+v)*z-N*(u-w)=0'],
       two_line_condition='N!=0, N+v=0, u-w=0',
       full_quadratic_columns_on_lines_checked=24,
       original_linear_and_quadratic_relations=True,
       all_degree_generation_only_under_actual_window=True)


def verify_quartics(kind,verbose=False):
    T,u,v,m,n=source.tau,source.u,source.v,source.m,source.n
    z=s.Symbol('z');delta=2*u-1+1/T
    data=source.model()
    substitution={m:0,n:-T**4*z**2,v:z**2-delta*z}
    inputs=[s.factor(f.subs(substitution,simultaneous=True)) for f in data['inputs']]
    if kind=='two_lines':
        inputs=[s.factor(f.subs(u,(1-1/T)/2)) for f in inputs]
        parameters=(T,z);expected_rank=61
    elif kind=='all_P_zero':parameters=(T,u,z);expected_rank=63
    else:raise ValueError(kind)
    data['inputs']=inputs;data['parameters']=parameters
    operator,powers,denominator,monomials=source.relation_operator(data,4,with_kernel=False)
    assert operator.shape==(97,70)
    assert source.unit_on_chart(denominator)
    certificate={}
    rows,context=polynomial_kernel_flint(operator,parameters,certificate=certificate,
        verbose=verbose,name=kind,native=True)
    assert certificate['rank']==expected_rank
    assert len(rows)==70-expected_rank
    assert all(x!=0 for x in certificate['free_coordinates'])
    assert certificate['original_operator_kernel_verified']
    return dict(parameter_base=[str(x) for x in parameters],
       original_operator_shape=list(operator.shape),
       generic_rank=expected_rank,generic_kernel_dimension=70-expected_rank,
       all_fibre_kernel_lower_bound=70-expected_rank,
       full_original_polynomial_identities_verified=True,
       specialization_argument='all rank-plus-one minors vanish identically on the integral parameter base',
       specialized_frame_independence_claimed=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);parser.add_argument('--verbose',action='store_true')
    args=parser.parse_args()
    data,results=construct_frames()
    support=verify_support(data,results)
    print('PASS cusp m=0: P!=0 support at most five points; P=0 exact one/two-line support.',flush=True)
    quartics={kind:verify_quartics(kind,args.verbose) for kind in ('all_P_zero','two_lines')}
    print('PASS original quartic generic ranks 63,61; uniform kernel lower bounds 7,9.',flush=True)
    output=dict(date='2026-12-03',version=1,support=support,quartics=quartics)
    if args.json:args.json.write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
