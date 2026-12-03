#!/usr/bin/env python3
"""Complete support bound for attached node g12=1,s=0 from original frames.

2026-12-03 / v1. All r!=0,u,w,j are retained. Unit Schur identities
force the d=1 plane a=-j,c=0. P!=0 reduces to a conic and a cubic with
unit leading coefficient. P=0 has only common-root lines. Every d=0
point is assigned to a cubic root/line or to the single fixed point Pc.
No cached frame, generic rank specialization, or discriminant division.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_attached_general as source
from verify_cubic_cone_genus_two_attached_node_relations import construct_frames
from verify_cubic_cone_genus_two_attached_node_nonzero_jet import schur,zero


def verify():
    data,frames=construct_frames('normalized')
    L=frames[1]['normalized_matrix'];N=frames[2]['matrix'];M=L.row_join(N)
    a,b,c,d,e=data['variables'];r,u,w,j,s=source.r,source.u,source.w,source.j,source.jet
    B,E,z,X=sp.symbols('B E z X')
    affine=M.xreplace({d:1,s:0})
    S=sp.Matrix(3,affine.cols,lambda ii,q:sp.cancel(affine[[0,2,3][ii],q]-
        affine[[0,2,3][ii],2]*affine[1,q]))
    assert S[:,3]==sp.Matrix([0,-(a+c*r**2+j)/r,c])
    # If this column is nonzero and rank S<=1, the first row vanishes.
    zero(sp.Matrix([S[0,0],S[0,1]]).jacobian((b,e)).det()+1/r**2)
    solved=sp.solve([S[0,0],S[0,1]],(b,e),dict=True)
    assert len(solved)==1
    assert all(source.unit_on_chart(sp.denom(sp.cancel(value)),(r,)) for value in solved[0].values())
    eliminated=S.subs(solved[0],simultaneous=True).applyfunc(sp.cancel)
    zero(eliminated[0,18]+r**2*(a+c*r**2+j))
    zero(eliminated[0,15]-r*(a*r+c*r**3+c+j*r))
    # Thus a=-j,c=0; the assumed nonzero column is impossible.
    plane=S.xreplace({a:-j,c:0})
    bs=-(j*r**3+j*u+r**3*u*w-r**3+u*w**2-w)/r**2
    es=(-j+r**3*(u-w)-w**2+1)/r**2
    P=(j+u*w-1)**2+j*(u-w)**2
    transformed=(sp.diag(1,1/r,1)*plane.subs({b:B+bs,e:E+es},simultaneous=True)).applyfunc(sp.cancel)
    W=(transformed[:,:2]*sp.Matrix([[1,0],[r**2*(1-u),-r**2]])).applyfunc(sp.cancel)
    D0=j+w**2;F0=u*D0-w;H0=u**2*D0-2*u*w+1
    expected=sp.Matrix([[B,E],[P/r**2-j*E,B],[-F0*B+H0*E+r*u*P,-D0*B+F0*E+r*P]])
    assert (W-expected).applyfunc(sp.cancel).is_zero_matrix
    zero(W[:2,:].det()-(B**2+j*E**2-P*E/r**2))
    zero(W.subs({B:0,E:0}).extract([1,2],[0,1]).det()-P**2/r)
    H=r**3*(z-u)*(z**2+j)-j*(z-u)**2-(w*(z-u)+1)**2
    point={B:z*P/(r**2*(z**2+j)),E:P/(r**2*(z**2+j))}
    zero(W.extract([0,2],[0,1]).det().subs(point,simultaneous=True)-
         P**2*H/(r**4*(z**2+j)**2))
    assert sp.Poly(H,z).degree()==3 and sp.Poly(H,z).LC()==r**3
    # P=0 and z^2+j=0: J(z) J(-z)=P, and the remaining minor factors.
    J=z**2-(u-w)*z-(u*w-1)
    Km=z**2-(u+w)*z+(u*w-1)
    zero(P.subs(j,-z**2)-J*J.subs(z,-z))
    direction=j*(z-u)**2+(w*(z-u)+1)**2
    zero(direction.subs(j,-z**2)+J*Km)
    zero(J.subs(z,-z)+Km-2*z*(z-w))
    zero(J.subs(z,-z).subs(z,w)-1)
    # Full original quadratic sufficiency on each common-root line,
    # checked with a constant first component, so no line coordinate is inverted.
    root={w:X+1/X-u,j:-(u-X)**2};zz=u-X
    zero((bs-zz*es).subs(root,simultaneous=True))
    line=transformed.subs(root,simultaneous=True).subs({B:zz*E},simultaneous=True)
    slope=sp.cancel((F0-D0*zz).subs(root,simultaneous=True))
    for q in range(line.cols):
        zero(line[1,q]-zz*line[0,q]);zero(line[2,q]-slope*line[0,q])
    print('d=1: forced plane, conic/cubic, and full common-root lines PASS',flush=True)

    boundary,pivot=schur(M.xreplace({d:0,e:1,s:0}),[0,2],[1,2]);zero(pivot+1/r)
    zero(boundary[0,11]-c*r**6)
    zero(boundary[0,8].subs(c,0)-r**2*a*(b-u))
    zero(boundary[1,11].subs({b:u,c:0})+r**5*a)
    h=(b-u)*(b**2+j)
    g=(r**3+u)*h-H.subs(z,b)
    zero(boundary[1,11].subs({a:0,c:0})-r**4*h)
    zero(boundary[1,8].subs({a:0,c:0})-r**2*g)
    zero(g.subs(b,u)-1)
    # d=e=0,b=1 would force s=-r^-4; at s=0 its remaining row is a unit.
    bb,pivot=schur(M.xreplace({d:0,e:0,b:1,s:0}),[0,3],[0,2]);zero(pivot-1)
    zero(bb[1,11]-r**5*(a*r-1));zero(bb[0,1]-(a+c*r**2)/r**2)
    zero(bb[1,1].subs({a:1/r,c:-1/r**3})-1/r**4)
    # d=b=e=0 leaves only Pc, by original quadratic unit obstructions.
    for cc in (c,sp.Integer(0)):
        part=M.xreplace({a:1,b:0,c:cc,d:0,e:0,s:0})
        prows=[1,3] if cc==c else [1,2]
        reduced,_=schur(part,prows,[0,3])
        zero(reduced[1,9]-(-1/(c*r) if cc==c else -1))
    pc_schur,_=schur(M.xreplace({a:0,b:0,c:1,d:0,e:0,s:0}),[1,3],[1,3])
    assert pc_schur.is_zero_matrix
    print('d=0: cubic-pole points or common-root line endpoints, plus Pc PASS',flush=True)
    return dict(original_complete_frames=True,s_zero=True,g12=1,r_nonzero=True,
        P=str(P),unit_cubic_leading_coefficient=str(r**3),
        P_nonzero_support='at most three cubic-root points plus Pc',
        P_zero_support='at most two common-root lines plus Pc',
        full_original_line_identities=True,all_projective_boundary_checked=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
