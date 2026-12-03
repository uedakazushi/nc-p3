#!/usr/bin/env python3
"""All-parameter support certificates for node attached g12=1, s!=0.

2026-12-03 / v1. Rebuilds the original complete 4/24 frames, then checks
unit Schur identities on d=1 and all d=0 charts. The base cubic may vanish
identically: both complete exceptional charts are kept, with original
nonzero quadrics and projective rational-curve covers of degree <=3/4.
This certifies support CONTAINMENT, not equality of the full Fitting ideal.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_attached_general as source
from verify_cubic_cone_genus_two_attached_node_relations import construct_frames


def schur(matrix,rows,columns):
    other=[i for i in range(matrix.rows) if i not in rows]
    pivot=matrix.extract(rows,columns)
    result=matrix.extract(other,range(matrix.cols))-matrix.extract(other,columns)*pivot.inv()*matrix.extract(rows,range(matrix.cols))
    return result.applyfunc(sp.cancel),sp.factor(pivot.det())


def zero(value):
    assert sp.cancel(value)==0,value


def verify():
    data,frames=construct_frames('normalized')
    L=frames[1]['normalized_matrix'];N=frames[2]['matrix'];M=L.row_join(N)
    a,b,c,d,e=data['variables'];r,u,w,j,s=source.r,source.u,source.w,source.j,source.jet
    Z,X=sp.symbols('Z X')
    # Affine d=1: the displayed two linear columns have a unit determinant.
    affine=M.xreplace({d:1,a:s*Z-r**2*c-j})
    S,pivot=schur(affine,[0,1],[2,3]);zero(pivot-s/r)
    zero(sp.diff(S[0,10],b)-r**3) # original quadratic column 6
    bvalue=sp.cancel(-(S[0,10]-r**3*b)/r**3)
    T=S.xreplace({b:bvalue}).applyfunc(sp.cancel)
    hyperbola=(r*c+s*w)*(r*u-Z)-r*s
    zero(T[0,27]+r**3*T[0,1]-hyperbola) # original quadratic column 23
    E=X**2-(u+w)*X+1
    av=-j-r*s*E/X
    cv=s*(1-w*X)/(r*X)
    bv=(u-X)*e+(r**3*X+1)*E/(r**2*X)
    Q=(u-X)**2-av
    R=sp.cancel(r**3*X*Q+(1-w*X)**2-av*X**2)
    K=u-w-X*(1+av-w**2)
    G=r**2*X*Q*e+E*K
    substitution={Z:r*(u-X),c:cv}
    zero(hyperbola.xreplace(substitution))
    zero(T[0,27].xreplace(substitution)-r*s*R/X)
    zero(T[0,0].xreplace(substitution)-((u-w)*R-G)/(r*X))
    zero(bvalue.xreplace(substitution)-bv+R/(r**2*X))
    coefficients=[r*(r**2+s),j+r**4*s-2*r**3*u-r*s*(u+w)+w**2,
                  j*r**3-r**4*s*(u+w)+r**3*u**2+r*s-2*w,r**4*s+1]
    assert sp.Poly(R,X).all_coeffs()==[sp.expand(x) for x in coefficients]
    # Q=R=0 with E!=0 is affine-empty. Work on that exact chart without
    # dividing any parameter: w=u+1/X-X and j makes Q=0.
    ws=u+1/X-X
    es=sp.cancel(E.subs(w,ws))
    js=sp.cancel(-(u-X)**2-r*s*es/X)
    noncommon={w:ws,j:js}
    zero(Q.subs(noncommon,simultaneous=True))
    zero(R.subs(noncommon,simultaneous=True))
    zero(K.subs(noncommon,simultaneous=True)+es/X)
    zero(G.subs(noncommon,simultaneous=True)+es**2/X)
    # The actual line on a common root is checked using every original column.
    line={w:X+1/X-u,j:-(u-X)**2}
    line_point={a:(u-X)**2,b:(u-X)*e,c:s*(u-X)/r,d:1}
    line_matrix=M.subs(line,simultaneous=True).subs(line_point,simultaneous=True)
    line_schur,line_pivot=schur(line_matrix,[0,1],[2,3])
    zero(line_pivot-s/r)
    assert line_schur.is_zero_matrix
    print('d=1: unit hyperbola, full common-root line and cubic equations PASS',flush=True)

    # Boundary d=0,e=1. The first quadratic condition forces c=0.
    boundary,pivot=schur(M.xreplace({d:0,e:1}),[0,2],[1,2]);zero(pivot+1/r)
    zero(boundary[0,11]-c*r**6)
    zero(boundary[0,8].subs(c,0)-r**2*a*(b-u))
    J=b**2-(u-w)*b-(u*w-1);q=b**2+j
    h=(b-u)*q-r*s*J
    boundary_X=u-b
    boundary_R=sp.cancel(R.subs(X,boundary_X))
    g=sp.cancel(boundary_R+(r**3+u)*h)
    zero(boundary[1,11].subs({a:0,c:0})-r**4*h)
    zero(boundary[1,8].subs({a:0,c:0})-r**2*g)
    zero(h.subs(b,u)+r*s) # hence X!=0
    zero(Q.subs(X,boundary_X)+h/boundary_X)
    # a!=0 forces b=u, a=-s, then s=-r^2.
    zero(boundary[1,11].subs({b:u,c:0})+r**5*(a+s))
    zero(boundary[1,0].subs({b:u,c:0,a:-s})-(r**2+s)/r**2)
    pinf={a:r**2,b:u,c:0,d:0,e:1,s:-r**2}
    pinf_schur,_=schur(M.subs(pinf,simultaneous=True),[0,2],[1,2])
    assert pinf_schur.is_zero_matrix
    # Boundary d=e=0,b=1. The unit quadratic fixes a=1/r, then c=-r^-3.
    boundary_b,pivot=schur(M.xreplace({d:0,e:0,b:1}),[0,3],[0,2]);zero(pivot-1)
    zero(boundary_b[1,11]-r**5*(a*r-1))
    zero(boundary_b[0,1]-(a+c*r**2)/r**2)
    zero(boundary_b[1,1].subs({a:1/r,c:-1/r**3})-(s+1/r**4))
    pzero={a:1/r,b:1,c:-1/r**3,d:0,e:0,s:-1/r**4}
    pzero_schur,_=schur(M.subs(pzero,simultaneous=True),[0,3],[0,2])
    assert pzero_schur.is_zero_matrix
    # Boundary b=d=e=0. a!=0,c!=0 and a!=0,c=0 each have a unit obstruction.
    for cc in (c,sp.Integer(0)):
        part=M.xreplace({a:1,b:0,d:0,e:0,c:cc})
        prows=[1,3] if cc==c else [1,2]
        reduced,_=schur(part,prows,[0,3])
        zero(reduced[1,9]-(-1/(c*r) if cc==c else -1))
    pc={a:0,b:0,c:1,d:0,e:0}
    pc_schur,_=schur(M.xreplace(pc),[1,3],[1,3]);assert pc_schur.is_zero_matrix
    print('d=0: all charts, two endpoint points and fixed Pc PASS',flush=True)

    # Complete R=0 classification. Highest/constant coefficients force
    # s=-r^2,r^6=1; the remaining product is (u-w)(r^3(u+w)+2).
    jzero=1+r**3*(u-w)-w**2
    rem=sp.cancel(coefficients[2].subs({s:-r**2,j:jzero},simultaneous=True)
                  -(u-w)*(r**3*(u+w)+2))
    assert sp.rem(sp.Poly(sp.fraction(rem)[0],r),sp.Poly(r**6-1,r)).is_zero
    exceptional=[]
    for rho in (sp.Integer(1),sp.Integer(-1)):
        for family in ('A','B'):
            substitution={r:rho,s:-1,w:u if family=='A' else -2*rho-u,
                          j:1-u**2 if family=='A' else -(u+rho)**2}
            zero(R.subs(substitution,simultaneous=True))
            Ep=sp.factor(E.subs(substitution,simultaneous=True))
            ap=sp.factor(av.subs(substitution,simultaneous=True))
            cp=sp.factor(cv.subs(substitution,simultaneous=True))
            Qp=sp.factor(Q.subs(substitution,simultaneous=True))
            Gp=sp.factor(G.subs(substitution,simultaneous=True))
            if family=='A':
                zero(Qp-Ep*(X-rho)/X)
                zero(Gp-Ep*((X-rho)*e-rho*Ep))
                ev=rho*Ep/(X-rho);den=X*(X-rho)
                quad=(a+c)*(b-u*e)-rho*c*e+(u+rho)*d*(2*a-u*b+(u**2-1)*(e-2*d))
                degree_bound=3
            else:
                Jp=X**2-2*(u+rho)*X-1
                zero(Qp-(X+rho)*Jp/X)
                zero(Gp-(X+rho)*(Jp*e+rho*(X+rho)**2*(2*(u+rho)-X-rho)))
                ev=rho*Ep*(X-2*u-rho)/Jp;den=X*Jp
                quad=(a+c)*(b-u*e)-rho*c*e-(u+rho)*(u+2*rho)*b*d+(u+rho)**3*d*e
                degree_bound=4
            bp=sp.cancel(bv.subs(substitution,simultaneous=True).subs(e,ev))
            vector=[sp.cancel(den*x) for x in (ap,bp,cp,1,ev)]
            assert all(sp.denom(x)==1 for x in vector)
            assert max(sp.Poly(x,X).degree() for x in vector)<=degree_bound
            left=[sp.Poly(x,X).nth(0) for x in vector]
            right=[sp.Poly(x,X).nth(degree_bound) for x in vector]
            Pzero=sp.Matrix([1/rho,1,-1/rho**3,0,0]);Pinf=sp.Matrix([1,u,0,0,1])
            assert left[1] and right[4]
            for x,y in zip(left,Pzero):zero(x-left[1]*y)
            for x,y in zip(right,Pinf):zero(x-right[4]*y)
            source_inputs=[sp.cancel(f.subs(substitution,simultaneous=True)) for f in data['inputs']]
            zero(quad.subs(dict(zip(data['variables'],source_inputs)),simultaneous=True))
            assert sp.Poly(quad,*data['variables']).coeff_monomial(a*b)==1
            exceptional.append(dict(rho=int(rho),family=family,curve_degree_at_most=degree_bound,
                original_nonzero_quadric=True,endpoint_points_on_curve=True))
    # Normalize arbitrary r^3=rho to r=rho by t=zeta*T, zeta^3=1.
    zeta=sp.symbols('zeta')
    for rho in (sp.Integer(1),sp.Integer(-1)):
        original=[f.subs({r:rho*zeta,s:-zeta**2},simultaneous=True).subs(source.t,zeta*source.t)
                  for f in data['inputs']]
        target=[f.subs({r:rho,s:-1},simultaneous=True) for f in data['inputs']]
        for left,right,weight in zip(original,target,[zeta**2,1,1,zeta**2,1]):
            numerator=sp.fraction(sp.cancel(left-weight*right))[0]
            assert sp.Poly(numerator,zeta).rem(sp.Poly(zeta**3-1,zeta)).is_zero
    print('R identically zero: exhaustive two charts, original quadrics, cubic/quartic covers PASS',flush=True)
    return dict(original_complete_frames=True,unit_schur_support=True,
        s_nonzero=True,r_nonzero=True,g12=1,R_coefficients=[str(x) for x in coefficients],
        R_nonzero_cover='at most three projective-root fibres, each a point or common-root line, plus Pc',
        line_condition='E(X)=0 and (u-X)^2+j=0',
        exceptional=exceptional,support_is_containment=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
