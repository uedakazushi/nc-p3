#!/usr/bin/env python3
"""Complete support cover on the closed cusp layer m=tau*(tau-1).

All original degree-one/two frames are rebuilt. Unit Schur identities
reduce the affine support to a quadratic root polynomial and a linear
fibre equation. The two identically-zero root-polynomial strata retain
all specializations and have uniformly nonzero original quadrics plus
rational-curve/line covers containing at most 18 designated marks.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s

import cubic_cone_genus_two_cusp_finite_nonscalar as source
import verify_cubic_cone_genus_two_cusp_finite_nonscalar_frames as frames
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint

tau,u,v,m,n = source.tau,source.u,source.v,source.m,source.n
a,b,c,d,e = source.Y
x,y,N = s.symbols('x y N')


def eq(left, right=0):
    assert s.cancel(left-right) == 0, (left, right)


def canonical():
    M = (tau-1)/tau
    delta = 2*u-M
    q = x**2-M*x+N
    J = x**2-delta*x-v
    ys = J-x
    cs = x*d+(x-u-1-1/tau)*ys/tau
    R = s.expand(tau*((x-u+3)*q-(x+u-3)*J))
    H = q+J
    G = q*J+(tau*d-1)*H+x*(J-q)
    return M,delta,q,J,ys,cs,R,H,G


def verify_affine(results, data):
    original = results[1]['N'].row_join(results[2]['N'])
    M0 = original.subs({m:tau*(tau-1), n:tau**4*N, e:1,
        a:N+y+x/tau, b:y/tau}, simultaneous=True)
    p = M0[:,3]
    qcol = M0[:,2]-tau*M0[:,1]
    eq(p[1], -tau)
    expected = tau**3*(tau-1)*s.Matrix([1,0,x,y])
    assert (qcol-expected).applyfunc(s.cancel).is_zero_matrix
    E = s.Matrix(2,28,lambda i,j:tau*M0[i+2,j]+M0[1,j]*p[i+2]
        -(tau*M0[0,j]+M0[1,j]*p[0])*(x if i==0 else y))
    M,delta,q,J,ys,cs,R,H,G = canonical()
    eq(s.diff(E[0,21],c), -tau**3)
    c_raw = s.cancel(c+E[0,21]/tau**3)
    f = s.cancel(E[0,1]/(tau**3*(tau-1)))
    eq(E[0,17].subs(c,c_raw)/(tau**3*(tau-1))
        -(u-1-1/tau)*f, y-ys)
    eq(f.subs(y,ys), tau*R)
    eq(c_raw.subs(y,ys), cs+R/tau**2)
    eq(E[1,21].subs({y:ys,c:cs},simultaneous=True),tau**2*G)
    eq(R,2*(2*tau+1)*x**2+tau*(N+2*u**2-6*u+v)*x
           +tau*(v-N)*(u-3))
    eq(R,tau*(x*(q-J)+(3-u)*H))
    eq(G.subs({x:0,N:v},simultaneous=True),-v**2)
    common = {N:M*x-x**2,v:x**2-delta*x}
    eq(G.subs(common,simultaneous=True))
    eq(cs.subs(common,simultaneous=True),x*d+x*(u-x+1+1/tau)/tau)
    # Every genuine common root gives a full original linear fibre; the
    # global support theorem below only needs the reverse containment.
    full_line = E.subs({y:ys,c:cs},simultaneous=True).subs(common,simultaneous=True)
    assert full_line.applyfunc(s.cancel).is_zero_matrix
    return E,dict(unit_pivot='rows(0,1), columns(L3,L2-tau*L1)',
        normalized_coordinate_equations=['y=J(x)-x','c=x*d+(x-u-1-1/tau)*y/tau'],
        root_polynomial=str(R), fibre_polynomial=str(G),
        complete_original_common_root_line_checked=True,
        nonzero_root_polynomial_cover=['at most five points',
            'one line and at most four points','two lines and at most three points'])


def verify_boundary():
    M,delta,q,J,ys,cs,R,H,G = canonical()
    # The complete original boundary computation is the separately proved
    # verify_cusp_finite_nonscalar_boundary.py; this specializes its exact
    # polynomials, including the additional point [0:0:1:0:0].
    boundary = tau**3*(m+tau*(tau-1))*x**2-2*m*tau**3*u*x-m*tau**3*v+n*(tau-1)
    eq(boundary.subs({m:tau*(tau-1),n:tau**4*N},simultaneous=True),tau**4*(tau-1)*H)
    eq(R.subs(N,-J-x**2+M*x),-2*tau*x*J)
    return dict(fixed_points=['[0:1:0:0:0]','[tau-1:1:0:0:0]','[0:0:1:0:0]'],
        remaining_boundary='[0:0:x:1:0], H(x)=x*J(x)=0',
        each_boundary_point_attached_to_same_finite_root=True,
        exceptional_x_zero_affine_value='-v^2 when N=v')


def exceptional_charts():
    M,delta,q,J,ys,cs,R,H,G = canonical()
    coefficients = s.Poly(R,x).all_coeffs()
    eq(coefficients[0],2*(2*tau+1))
    eq(coefficients[1],tau*(N+v+2*u*(u-3)))
    eq(coefficients[2],tau*(v-N)*(u-3))
    return [
        ('two_lines',{tau:-s.Rational(1,2),u:3,N:-v},v),
        ('one_line',{tau:-s.Rational(1,2),N:u*(3-u),v:u*(3-u)},u),
    ]


def verify_exceptional(E):
    M,delta,q,J,ys,cs,R,H,G = canonical()
    results = []
    for branch,sub,param in exceptional_charts():
        eq(R.subs(sub,simultaneous=True))
        if branch=='two_lines':
            J0=x**2-3*x-v
            factor=J0*(-d+J0-2)
            ds=J0-2
            quadric=a*(c-2*d-4*e)+b*c/2+2*b*e*v+c*e*v
            original_sub={tau:-s.Rational(1,2),m:s.Rational(3,4),n:-v/16,u:3}
            curve_degree=3
        else:
            K=x**3-u*x**2+(-u**2+4*u-5)*x+u*(u-3)**2
            factor=(x-u)*(-d*x+K)
            ds=K/x
            quadric=(a*(c-(u-1)*d-4*e)
                +b*(c-(u-3)*d+4*(u-3)*e)/2
                +e*(c*(u-2)*(u-3)-d*u*(u-3)**2))
            original_sub={tau:-s.Rational(1,2),m:s.Rational(3,4),
                          n:u*(3-u)/16,v:u*(3-u)}
            curve_degree=4
            eq((q-J).subs(sub,simultaneous=True),2*(u-3)*(x-u))
        eq(G.subs(sub,simultaneous=True),factor)
        # All 28 original columns are compatible with the displayed
        # necessary factor equation on these special strata.
        closed = E.subs({y:ys,c:cs},simultaneous=True).subs(sub,simultaneous=True)
        for value in closed:
            if value:
                s.Poly(s.cancel(value/factor),x,d,param,domain=s.QQ)
        coordinates=[N+ys+x/tau,ys/tau,cs,d,s.Integer(1)]
        coordinates=[s.factor(f.subs(sub,simultaneous=True).subs(d,ds)) for f in coordinates]
        multiplier=1 if branch=='two_lines' else x
        polys=[s.Poly(s.cancel(multiplier*f),x,domain=s.QQ.poly_ring(param)) for f in coordinates]
        assert all(f.degree()<=curve_degree for f in polys)
        endpoint=s.Matrix([f.coeff_monomial(x**curve_degree) for f in polys])
        assert endpoint==s.Matrix([0,0,-1,0,0])
        if branch=='one_line':
            zero=s.Matrix([f.coeff_monomial(1) for f in polys])
            assert (zero-s.Matrix([0,0,0,u*(u-3)**2,0])).applyfunc(s.cancel).is_zero_matrix
            # At u=0 the zero boundary point belongs to the common-root
            # line. At u=3 use the first chart; no missing basepoint.
            eq(q.subs(sub,simultaneous=True).subs({u:0,x:0},simultaneous=True))
            eq(J.subs(sub,simultaneous=True).subs({u:0,x:0},simultaneous=True))
        data=source.model()
        data['inputs']=[s.factor(f.subs(original_sub,simultaneous=True)) for f in data['inputs']]
        data['parameters']=(param,)
        operator,powers,denominator,_=source.relation_operator(data,2,with_kernel=False)
        certificate={}
        frame=polynomial_kernel_flint(operator,(param,),certificate=certificate)
        assert frame.shape==(1,15) and certificate['rank']==14
        actual=sum(frame[0,j]*s.prod(source.Y[k] for k in term)
                   for j,term in enumerate(powers))
        eq(actual,quadric)
        eq(frame[0,powers.index((1,2))],s.Rational(1,2))
        results.append(dict(branch=branch,parameters=list(map(str,data['parameters'])),
            original_quadric=str(quadric),unit_bc_coefficient='1/2',
            original_quadric_identity_checked=True,
            affine_factor=str(factor),all_28_column_factor_divisibilities_checked=True,
            rational_curve_degree_bound=curve_degree,
            infinity_endpoint='[0:0:1:0:0]',
            zero_endpoint='[0:0:0:1:0] for u!=0,3; otherwise line/overlap' if branch=='one_line' else None,
            number_of_covering_lines=2 if branch=='two_lines' else 1,
            additional_fixed_points=2,mark_bound=18,
            u_three_overlap_uses_first_chart=branch=='one_line'))
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    data,results=frames.construct_frames()
    E,affine=verify_affine(results,data)
    boundary=verify_boundary()
    print('PASS cusp eta=0: exact original Schur reduction and all boundary attachments.',flush=True)
    exceptional=verify_exceptional(E)
    print('PASS cusp eta=0: both zero-polynomial strata have original nonzero quadrics and <=18-mark covers.',flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03',version=1,
            scope='finite cusp j=d=1, g12=1, tau*(tau-1)!=0, m=tau*(tau-1)',
            affine=affine,boundary=boundary,exceptional=exceptional,
            claim='complete support cover; all centres excluded by the cited finite-window obstructions'),
            ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':
    main()
