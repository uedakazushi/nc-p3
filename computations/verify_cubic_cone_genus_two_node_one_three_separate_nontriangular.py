#!/usr/bin/env python3
"""Original support certificates for separate nodal (1,3), g12=1.

2026-12-03 / v1.  Rebuild the original complete R1/R2 frames.  The
certificates use only r!=0, retain lambda=0, and cover every projective
boundary.  They prove support containment; no equality of determinantal
ideals or generic-frame specialization is assumed.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_node_one_three as source
from verify_cubic_cone_genus_two_node_one_three_quadratic_relations import construct_frames

r,alpha,lam,u,w=source.r,source.alpha,source.lam,source.g11,source.g22
a,b,c,d,e=source.Y
X,Z=sp.symbols('X Z')
zero=source.zero


def schur(matrix,pivots,pivot_rows,remaining_rows):
    return (matrix[remaining_rows,:]
        -pivots[remaining_rows,:]*pivots[pivot_rows,:].inv()
        *matrix[pivot_rows,:]).applyfunc(sp.factor)


def minor2(matrix,i,j,rows=(1,2)):
    s,t=rows
    return sp.factor(matrix[s,i]*matrix[t,j]-matrix[s,j]*matrix[t,i])


def verify():
    data,L,N,cert=construct_frames('separate','g12')
    L=L.subs(source.g12,1).applyfunc(sp.factor)
    N=N.subs(source.g12,1).applyfunc(sp.factor)
    M=sp.Matrix.hstack(L,N)
    p=L[:,3]
    q=(L[:,1]-L[:,0]-u*L[:,2]).applyfunc(sp.factor)
    h=L[:,2]
    k=(L[:,0]-w*L[:,2]/r).applyfunc(sp.factor)
    zero(p-sp.Matrix([e/r,0,alpha*e,d]))
    zero(q-sp.Matrix([(1-r**3)*e/r**2,-r*e,
        -alpha**2*lam*e+b*r+c*lam-d+u*e,a-u*b-w*r*e]))
    zero(sp.Matrix.hstack(p,q)[[0,1],:].det()+e**2)
    zero(sp.Matrix.hstack(p,h)[[3,1],:].det().subs(e,0)-r*d**2)

    # On e=1 the two pivot rows are units.  Four short necessary equations
    # are exact differences of original Schur entries, with r-unit factors.
    E=schur(sp.Matrix.hstack(h,k,N).subs(e,1),
        sp.Matrix.hstack(p,q).subs(e,1),[0,1],[2,3])
    A=c-alpha**2
    F=1+r**2*X
    H=(X+w)**2-alpha**2
    Q=X**2+(alpha+w-u*r)*X+r**2
    f1=Q-lam*r*X*A
    f2=A*F-H
    f3=A*(r*b+alpha*r**2-2)-2*alpha*(X+w+alpha)
    f4=r*X*(a-u*b)+b*r**2+alpha*r**3-X*(X+w)/r
    for polynomial,entry in [
        (f1,r**3*(E[0,18]-E[0,8])),
        (f2,-r**3*(E[1,1]-E[1,21])),
        (f3,-r**2*(E[0,1]-E[0,21])),
        (f4,-r**3*(E[1,18]-E[1,8]))]:
        zero(polynomial.subs(X,r*d-w)-entry)
    R=sp.expand(Q*F-lam*r*X*H)
    zero(R-F*f1-lam*r*X*f2)
    zero(R.subs(X,0)-r**2)
    zero(sp.Poly(R,X).coeff_monomial(X**3)-r*(r-lam))
    print('e1: four original Schur identities and nonzero cubic PASS',flush=True)

    # D3: e!=0 and e=0,d!=0 were excluded by the unit minors above.
    # On e=d=0,c=r, rank<=1 forces a=-u*lambda,b=-lambda.
    D=M.subs({a:-u*lam,b:-lam,c:r,d:0,e:0})
    pivot=L[:,0].subs({a:-u*lam,b:-lam,c:r,d:0,e:0})
    zero(pivot[1]+1)
    D=(D-pivot*D[1,:]/pivot[1]).applyfunc(sp.factor)
    zero(D[2,19]+lam)
    zero(D.subs(lam,0))
    boundary=L.subs({d:0,e:0,c:0})
    q_boundary=q.subs({d:0,e:0,c:0})
    zero(sp.Matrix.hstack(boundary[:,0],q_boundary)[[0,2],:].det()-b**2)
    zero(sp.Matrix.hstack(q,h).subs({b:0,c:0,d:0,e:0})[[3,2],:].det()+r*a**2)
    print('D3: empty for lambda!=0, sole low-degree point Pc for lambda=0 PASS',flush=True)

    # e=0,d=1: q forces b=(1-c*lambda)/r.  The original full frame then
    # forces c*lambda=1, a*r=1, lambda=r.
    v={e:0,d:1,b:(1-c*lam)/r}
    E01=schur(M.subs(v),sp.Matrix.hstack(p,h).subs(v),[3,1],[0,2])
    zero(E01[0,9]-(1-c*lam))
    zero(E01[1,9].subs(c,1/lam)-(a*r-1)/lam)
    zero(E01[1,6].subs(c,1/lam)-(lam-r)/lam)
    zero(E01.subs({lam:r,c:1/r,a:1/r},simultaneous=True))

    # e=d=0,c=1.  One original linear column has unit row1=-1/r.
    v={e:0,d:0,c:1}
    T=M.subs(v);pivot=L[:,0].subs(v)
    E001=schur(T,pivot,[1],[0,2,3])
    zero(E001[0,4]-b*(a-u*b))
    zero((E001[:,1]-u*E001[:,2])[2]-(a-u*b))
    detlin=minor2(E001,1,2)
    zero(detlin.subs(b,0)-(a*r+lam)**2/r)
    zero(detlin.subs(a,u*b)-(b*r+lam)**2/r)
    bad=E001.subs({a:-u*lam/r,b:-lam/r},simultaneous=True)
    zero(minor2(bad,6,19)+lam**2/r**5)
    point=E001.subs({a:-lam/r,b:0})
    zero(point[0,:]);zero(point[1,:]+r*point[2,:])
    zero(point.subs(lam,0))

    # e=d=c=0,b=1.  Two exact minors give H0=J1*J2=0.
    v={e:0,d:0,c:0,b:1}
    T=M.subs(v);pivot=L[:,0].subs(v)
    E000=schur(T,pivot,[0],[1,2,3])
    zero(E000[0,:])
    H0=(a-u)*(r*a-alpha-w)+r
    J1=r-(alpha+w)*(a-u)
    J2=r+(alpha-w)*(a-u)
    zero(minor2(E000,1,2)-H0)
    zero(minor2(E000,5,20)-r*J1*J2)
    zero(H0-J1-r*a*(a-u))
    zero(H0-J2-(a-u)*(r*a-2*alpha))
    S=u*(alpha+w)+r
    K=(alpha-w)*(2*alpha-u*r)+r**2
    zero(H0.subs(a,0)-S)
    zero(H0.subs(a,2*alpha/r)-K/r)
    # The K=0 point is covered without dividing alpha or any eigenvalue.
    v={a:2*alpha/r,b:1,c:0,d:0,e:0,
        u:(2*alpha-Z)/r,w:alpha+r**2/Z}
    zero(schur(M.subs(v,simultaneous=True),
        sp.Matrix.hstack(L[:,0],q).subs(v,simultaneous=True),[0,3],[1,2]))
    Pa=M.subs({a:1,b:0,c:0,d:0,e:0})
    zero(Pa[:2,:])
    print('all projective boundaries and their short original minors PASS',flush=True)

    # Boundary points correspond to roots of the SAME projective cubic.
    zero(R.subs(X,alpha-w)-K*(1+r**2*(alpha-w)))
    zero(R.subs({w:-alpha-r/u,X:r/u},simultaneous=True))
    # Full original-frame identities on the universal line.
    line={w:-alpha-r/u,a:-alpha*(u*r**3+1)/r**2,
        c:alpha**2,d:-alpha/r}
    zero(E.subs(line,simultaneous=True))

    # The only unresolved fibre of f1,f2 has lambda=0 and F=0.  The two
    # displayed charts cover H=Q=0 there.  No r^6-1 or alpha is inverted.
    plus={lam:0,u:(2*alpha-r**4)/r,w:alpha+r**-2}
    minus={lam:0,u:-r**3,w:r**-2-alpha}
    for mapping in (plus,minus):
        zero(Q.subs(mapping,simultaneous=True).subs(X,-r**-2))
        zero(H.subs(mapping,simultaneous=True).subs(X,-r**-2))
        zero(R.subs(mapping,simultaneous=True)-r**2*(X+r**-2)**2*(X+r**4))
    minus_line={**minus,a:alpha*(r**4-r**-2),
        b:2/r-alpha*r,d:-alpha/r}
    zero(E.subs(minus_line,simultaneous=True))
    conic={**plus,a:2*alpha*b/r+alpha*(r**4+r**-2),d:alpha/r}
    conic_equation=(c-alpha**2)*(r*b+alpha*r**2-2)-4*alpha**2
    ideal=sp.groebner([conic_equation],b,c,domain=sp.QQ.frac_field(r,alpha))
    for entry in E.subs(conic,simultaneous=True):
        quotients,remainder=ideal.reduce(sp.cancel(entry))
        zero(remainder)
        for quotient in quotients:
            assert source.unit_on_chart(sp.denom(sp.cancel(quotient)),(r,))
    print('universal line and both exceptional fibres, including collisions, PASS',flush=True)
    return dict(original_quadratic_shape=cert['original_shape'],
        original_quadratic_rank=36,complete_quadratic_kernel_dimension=24,
        parameter_domain='r != 0; alpha, lambda, u, w arbitrary; g12=1, detG=-r',
        finite_chart_short_equations=list(map(str,[f1,f2,f3,f4])),
        cubic=str(sp.factor(R)),cubic_constant='r^2',
        all_projective_boundaries_verified=True,
        low_D3='empty if lambda != 0; {Pc} if lambda=0; actual D3 is contained here',
        low_D2_support_caps=dict(curve_free_points=5,line_marks=7,
            minus_two_lines_marks=8,plus_conic_line_marks=10),
        claims='support containment and explicit curve identities; no determinantal ideal equality',
        numerical_fixtures_used_for_proof=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
