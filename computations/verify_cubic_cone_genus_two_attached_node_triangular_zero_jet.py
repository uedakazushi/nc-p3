#!/usr/bin/env python3
"""Attached node, triangular det-one joint, zero normal jet: full support bounds.

2026-12-03 / v1. Rebuilds the original complete linear/quadratic frames.
All r,u != 0 and all v,j are retained. A universal line plus a plane conic
reduces the residual support to a quadratic. Its identically-zero locus is
kept. All projective charts are covered, with no division by u^2-1 or P.
Original quartic kernels give uniform lower bounds 8/9/11 on the three
required integral charts. No particular generic kernel basis is specialized.
Only support containment is asserted, not equality of Fitting ideals.
"""
from __future__ import annotations
import argparse,json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_attached_general as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint
from verify_cubic_cone_genus_two_attached_node_relations import construct_frames
from verify_cubic_cone_genus_two_attached_node_nonzero_jet import schur,zero


def verify_support():
    data,frames=construct_frames('triangular')
    L=frames[1]['normalized_matrix'];N=frames[2]['matrix'];M=L.row_join(N)
    a,b,c,d,e=data['variables'];r,u,v,j,s=source.r,source.u,source.v,source.j,source.jet
    B,E,z=sp.symbols('B E z');delta=u-1/u
    bs=-v*(r**3*u+1)/(r**2*u)
    es=(u**2-1)*(r**3*u+1)/(r**2*u**2)
    P=v**2+j*delta**2
    affine=M.xreplace({d:1,s:0})
    S,pivot=schur(affine,[1],[3]);zero(pivot+1/u)
    assert S[:,2]==sp.Matrix([0,-(a+c*r**2+j)/r,c])
    zero(sp.Matrix([S[0,0],S[0,1]]).jacobian((b,e)).det()+u**2)
    zero(S[0,0]-(b-bs-u*v*(e-es)))
    zero(S[0,1]+u**2*(e-es))
    # A nonzero universal column forces the whole first Schur row to vanish.
    eliminated=S.xreplace({b:bs,e:es}).applyfunc(sp.cancel)
    line_equation=r*u*(a+c*r**2+j)+c
    zero(eliminated[0,22]+r*u*line_equation)
    line=eliminated.xreplace({a:-j-c*(r**2+1/(r*u))}).applyfunc(sp.cancel)
    assert line[0,:].is_zero_matrix
    for column in range(line.cols):zero(line[2,column]-r**2*u*line[1,column])
    # Thus the affine support is contained in this full original line or
    # the plane a=-j,c=0. On that plane every remaining point satisfies W.
    plane=S.xreplace({a:-j,c:0}).subs({b:B+bs,e:E+es},simultaneous=True)
    plane=(sp.diag(1,1/r,1)*plane).applyfunc(sp.cancel)
    W=(plane[:,:2]*sp.Matrix([[1,0],[-v/u,-1/u**2]])).applyfunc(sp.cancel)
    expected=sp.Matrix([[B,E],[P/r**2-j*E,B],
        [-v*B/u+(j*u**2+v**2)*E+r*u*P,-B/u**2+v*E/u]])
    assert (W-expected).applyfunc(sp.cancel).is_zero_matrix
    zero(W[:2,:].det()-(B**2+j*E**2-P*E/r**2))
    q=z**2+j
    H=r**3*u*q+(z/u-v)**2+j*u**2
    parametrization={B:z*P/(r**2*q),E:P/(r**2*q)}
    zero(W.extract([0,2],[0,1]).det().subs(parametrization,simultaneous=True)
         +P**2*H/(r**4*q**2))
    coefficients=sp.Poly(H,z).all_coeffs()
    assert len(coefficients)==3
    for actual,expected_coefficient in zip(coefficients,
            [r**3*u+1/u**2,-2*v/u,j*(r**3*u+u**2)+v**2]):
        zero(actual-expected_coefficient)
    # H identically zero iff (ru)^3=-1,v=0,j(u^4-1)=0.
    zero(H.subs(v,0)-((r**3*u+1/u**2)*q+j*(u**4-1)/u**2))
    J=v+delta*z;Jminus=v-delta*z;Jother=v-(u+1/u)*z
    zero(P.subs(j,-z**2)-J*Jminus)
    zero(H.subs(j,-z**2)-J*Jother)
    zero(Jother-Jminus+2*z/u)
    zero(sp.resultant(q,J,z)-P)
    root={j:-z**2,v:-delta*z}
    zero((bs-z*es).subs(root,simultaneous=True))
    common_line=plane.subs(root,simultaneous=True).xreplace({B:z*E}).applyfunc(sp.cancel)
    for column in range(common_line.cols):
        zero(common_line[1,column]-z*common_line[0,column])
        zero(common_line[2,column]+z*common_line[0,column])
    print('d=1: universal line, plane conic/quadratic and full common-root lines PASS',flush=True)

    # d=0,e=1. Two original unit-pivot columns force c=a=0. Remaining
    # conditions imply q(b)=H(b)=0, so every such point is a residual pole
    # or, on P=0, the endpoint of a common-root line.
    boundary,pivot=schur(M.xreplace({d:0,e:1,s:0}),[0,2],[1,3]);zero(pivot-r*u)
    zero(boundary[0,14]+c*r**6*u**2)
    zero(boundary[0,0]+a*u+c*r**2*(u-1))
    boundary=boundary.xreplace({a:0,c:0})
    qb=b**2+j;Kb=(b-u*v)**2+j*u**4
    zero(boundary[1,14]-r**4*u**3*qb)
    zero(boundary[1,21]-r**4*u*Kb)
    zero(H.subs(z,b)-r**3*u*qb-Kb/u**2)
    # d=e=0,b=1 is empty by a single original unit Schur entry.
    bb,pivot=schur(M.xreplace({d:0,e:0,b:1,s:0}),[0,3],[0,1]);zero(pivot-1)
    zero(bb[1,14]-r**5*u**2)
    # d=e=b=0,c=1: use the original minor itself, not a rational Schur
    # pivot which could vanish. Its two roots are Pc and the line endpoint.
    cc=M.xreplace({d:0,e:0,b:0,c:1,s:0})
    minor=cc.extract([1,3,2],[0,2,11]).det()
    zero(minor-a**3*r*u**2*(a*r*u+r**3*u+1))
    # The final chart c=0,a=1 is empty by a unit.
    aa,pivot=schur(M.xreplace({d:0,e:0,b:0,c:0,a:1,s:0}),[1,2],[0,2])
    zero(pivot-u/r);zero(aa[1,11]+r**3*u**2)
    print('d=0: all charts, residual poles, universal-line endpoint and Pc PASS',flush=True)

    # H=0,P!=0 forces u^2=-1,v=0,r^3=-u. Write r=u*zeta,zeta^3=1.
    # The original inputs at t=zeta*T differ only by constant coordinate
    # weights (zeta^2,1,1,zeta^2,1); G and s=0 remain unchanged.
    zeta=sp.symbols('zeta')
    old=[f.subs({r:u*zeta,s:0},simultaneous=True).subs(source.t,zeta*source.t)
         for f in data['inputs']]
    new=[f.subs({r:u,s:0},simultaneous=True) for f in data['inputs']]
    for left,right,weight in zip(old,new,[zeta**2,1,1,zeta**2,1]):
        numerator=sp.fraction(sp.cancel(left-weight*right))[0]
        assert sp.Poly(numerator,zeta).rem(sp.Poly(zeta**3-1,zeta)).is_zero
    print('identically-zero quadratic: exhaustive locus and original normalization PASS',flush=True)
    return dict(r_nonzero=True,u_nonzero=True,s_zero=True,g12_zero=True,
        original_complete_frames=True,full_original_universal_line=True,
        P=str(P),H=str(H),
        P_nonzero_H_nonzero='one line plus at most two points plus Pc',
        P_nonzero_H_zero='one smooth plane conic plus one line plus Pc',
        P_zero='at most three concurrent lines plus Pc; D3 is contained in their common point',
        boundary_covered_without_extra_parameter_division=True,support_is_containment=True)


def verify_quartics():
    r,u,v,j,s=source.r,source.u,source.v,source.j,source.jet
    z=sp.symbols('z')
    cases=[('all_zero_jet',{s:0},(r,u),8),
        ('common_root_zero_jet',{s:0,j:-z**2,v:-(u-1/u)*z},(r,u),9),
        ('zero_quadratic',{s:0,r:sp.I,u:sp.I,v:0},(),11)]
    results={}
    for name,substitution,units,bound in cases:
        data=source.model('node','triangular')
        data['inputs']=[sp.cancel(f.subs(substitution,simultaneous=True)) for f in data['inputs']]
        data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
            -set(data['source_variables']),key=sp.default_sort_key))
        imaginary=name=='zero_quadratic'
        if imaginary:
            assert data['parameters']==(j,)
            powers=list(combinations_with_replacement(range(5),4))
            polynomials=[sp.Poly(sp.expand(sp.prod(data['inputs'][i] for i in inds)),
                *data['source_variables']) for inds in powers]
            monomials=sorted(set().union(*(p.monoms() for p in polynomials)))
            cm=sp.Matrix([[p.coeff_monomial(mon) for p in polynomials] for mon in monomials])
            conjugate=cm.xreplace({sp.I:-sp.I})
            real=((cm+conjugate)/2).applyfunc(sp.expand)
            imag=((cm-conjugate)/(2*sp.I)).applyfunc(sp.expand)
            assert (cm-real-sp.I*imag).applyfunc(sp.expand).is_zero_matrix
            operator=real.row_join(-imag).col_join(imag.row_join(real));denominator=1
            assert cm.shape==(97,70) and operator.shape==(194,140)
        else:
            operator,powers,denominator,monomials=source.relation_operator(data,4,False)
            assert operator.shape==(97,70)
        certificate={}
        frame,context=polynomial_kernel_flint(operator,data['parameters'],certificate=certificate,
            native=True,verbose=True,name='attached_node_triangular_'+name)
        multiplier=2 if imaginary else 1
        assert certificate['rank']==multiplier*(70-bound)
        assert len(frame)==multiplier*bound and certificate['original_operator_kernel_verified']
        assert source.unit_on_chart(denominator,units)
        results[name]=dict(parameters=list(map(str,data['parameters'])),
            original_shape=[97,70],verified_shape=list(operator.shape),
            verified_generic_rank=certificate['rank'],rank_multiplier=multiplier,
            uniform_quartic_lower_bound=bound,denominator=str(denominator),
            original_kernel_identities=True,conjugate_u_minus_i_included=imaginary,
            rank_specialization_not_frame_specialization=True)
        print(name,'uniform original quartic bound',bound,'PASS',flush=True)
    return results


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=dict(support=verify_support(),quartics=verify_quartics())
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
