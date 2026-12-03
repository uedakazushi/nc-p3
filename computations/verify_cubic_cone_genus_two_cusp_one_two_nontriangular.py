#!/usr/bin/env python3
"""All projective low-degree support of cuspidal (j,d)=(1,2), j12=1.

2026-12-03 / v1.  Fresh original twelve coefficients and complete 4/24
relation frames.  All five parameters gamma,j11,j21,lambda,rho are affine.
The certificates use constant Schur pivots only.  Support containment,
curve fibres, and all e=0 charts are distinguished from ideal equality.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as sp

import cubic_cone_genus_two_cusp_one_two as source
from verify_cubic_cone_genus_two_cusp_one_two_relations import construct_frames


def zero(value):
    entries = list(value) if isinstance(value, sp.MatrixBase) else [value]
    for entry in entries:
        assert sp.expand(entry) == 0, sp.factor(entry)


def changed(matrix, substitution):
    """Simultaneous polynomial substitution, with no field simplification."""
    return matrix.applyfunc(lambda f: sp.expand(f.xreplace(substitution)))


def one_pivot(matrix, row, column=0):
    """Pivot times the residual; only pivots +1 or -1 occur below."""
    return (matrix[row,column]*matrix
            -matrix[:,column]*matrix[row,:]).applyfunc(sp.expand)


def verify():
    data, frames = construct_frames()
    L = frames[1]['matrix'].subs(source.j12, 1)
    N = frames[2]['matrix'].subs(source.j12, 1)
    M = L.row_join(N)
    a,b,c,d,e = source.Y
    gamma,u,v,rho,lam = (source.gamma,source.j11,source.j21,
                         source.rho,source.lam)
    C,X = sp.symbols('C X')
    expected_p = sp.Matrix([-e,0,gamma*e,d])
    zero(L[:,3]-expected_p)
    zero(L[[0,1],[3,2]].det()-e**2)

    # e=1: columns L3,L2 and rows 0,1 have determinant exactly one.
    affine = changed(M,{e:sp.Integer(1)})
    pivot = affine[:,[3,2]]
    zero(pivot[:2,:].det()-1)
    E = (affine[2:,:]-pivot[2:,:]*pivot[:2,:].inv()*affine[:2,:])
    E = E.applyfunc(sp.expand)
    original_C, original_X = c-gamma**2, d+gamma*rho
    F = (X-u+3*rho)*C+2*gamma*X
    J = X**2-2*u*X-v
    Q = J+lam*C
    G = C*(b-rho*X+(gamma+1)*rho**2)-X*(X-2*gamma*rho)
    a_value = X*b-rho*(X-gamma*rho)*(X-u-rho)
    coordinate_map = {C:original_C,X:original_X}
    zero(-E[0,23]-F.xreplace(coordinate_map))
    zero(E[0,21]-E[0,0]-Q.xreplace(coordinate_map))
    zero(E[1,23]-G.xreplace(coordinate_map))
    zero(E[1,21]-E[1,0]-(a-a_value.xreplace(coordinate_map)))
    root = (X-u+3*rho)*J-2*gamma*lam*X
    zero(root-((X-u+3*rho)*Q-lam*F))
    assert sp.Poly(root,X).LC() == 1
    assert sp.Poly(root,X).degree() == 3

    # C=0 does not require division by gamma: these polynomial identities
    # force X^2=0 and then v=0 on the reduced support.
    translated_E0 = sp.expand(E[0,0].xreplace({c:C+gamma**2,d:X-gamma*rho}))
    zero(translated_E0.subs(C,0)+(1-2*gamma)*Q.subs(C,0)
         -(u-X)*F.subs(C,0)-X**2)
    zero(Q.subs({C:0,X:0})+v)

    # The exceptional free-C fibre is exactly the union of two closed
    # parameter loci, since lambda=0 and X-u+3*rho=0 give these equations.
    zero(J.subs(X,u-3*rho)-(9*rho**2-u**2-v))
    zero(F.subs(X,u-3*rho)-2*gamma*(u-3*rho))

    # Every original Schur entry vanishes on the universal line v=0.
    universal_line = {v:sp.Integer(0),c:gamma**2,d:-gamma*rho,
                      a:-gamma*rho**2*(u+rho)}
    zero(changed(E,universal_line))

    # Extra two-line fibre: lambda=0,u=3*rho,v=0,X=0.
    extra_map = {lam:sp.Integer(0),u:3*rho,v:sp.Integer(0),
                 c:C+gamma**2,d:-gamma*rho,a:-4*gamma*rho**3}
    extra = changed(E,extra_map)
    extra_equation = C*(b+(gamma+1)*rho**2)
    zero(extra[1,23]-extra_equation)
    for entry in extra:
        # Leading coefficient of b*C is one; no parameter is inverted.
        assert sp.Poly(entry,b,C,gamma,rho).rem(
            sp.Poly(extra_equation,b,C,gamma,rho)).is_zero
    zero(root.subs({lam:0,u:3*rho,v:0})-X**2*(X-6*rho))

    # Plane conic: lambda=gamma=0,v=9*rho^2-u^2,X=u-3*rho.
    x0 = u-3*rho
    conic_map = {lam:sp.Integer(0),gamma:sp.Integer(0),v:9*rho**2-u**2,
                 c:C,d:x0,a:x0*b+4*rho**2*x0}
    conic = changed(E,conic_map)
    conic_equation = C*(b-u*rho+4*rho**2)-x0**2
    zero(conic[1,23]-conic_equation)
    for entry in conic:
        assert sp.Poly(entry,b,C,u,rho).rem(
            sp.Poly(conic_equation,b,C,u,rho)).is_zero
    zero(root.subs({lam:0,gamma:0,v:9*rho**2-u**2})
         -(X-u+3*rho)**2*(X-u-3*rho))
    print('affine unit Schur, monic cubic, all three curve fibres PASS',flush=True)

    # e=0,d!=0 is empty: an ORIGINAL mixed-degree minor is d^4.
    at_e_zero = changed(M,{e:sp.Integer(0)})
    zero(at_e_zero[[1,2,3],[1,3,21]].det()-d**4)
    boundary = changed(at_e_zero,{d:sp.Integer(0)})

    # c=1: L0 has pivot -1 in row 1.
    at_c_one = changed(boundary,{c:sp.Integer(1)})
    zero(at_c_one[1,0]+1)
    S = one_pivot(at_c_one,1)
    zero(S[3,23]+b)
    zero(S[2,23])
    zero(S[2,2]+b-lam)
    zero(S[2,1]+a+lam*(rho-u))
    # If b!=0, these equations force b=lambda,a=lambda(u-rho).
    # The full quadratic column N5 then contradicts b!=0.
    bad_candidate = changed(S,{a:lam*(u-rho),b:lam})
    zero(bad_candidate[2,9]-lam)
    zero(bad_candidate[[2,3],[9,23]].det()+lam**2)

    # b=0 gives (a+lambda*rho)^2=0, hence the single P_lambda.
    b_zero = changed(S,{b:sp.Integer(0)})
    zero(b_zero[[2,3],[1,2]].det()+(a+lam*rho)**2)
    P_lambda = changed(b_zero,{a:-lam*rho})
    zero(P_lambda[:2,:])
    zero(P_lambda[3,:]+rho*P_lambda[2,:])

    # c=0,b=1: the entire Schur system has precisely two equations.
    b_one = changed(boundary,{c:sp.Integer(0),b:sp.Integer(1)})
    zero(b_one[0,0]-1)
    T = one_pivot(b_one,0)
    zero(T[:2,:])
    zero(T[2,2]-1)
    zero(T[3,2]-(u-rho-a))
    residual = (T[3,:]-(u-rho-a)*T[2,:]).applyfunc(sp.expand)
    Ja = a**2-2*u*a-v
    expected_residual = sp.zeros(1,28)
    expected_residual[0,1] = Ja
    expected_residual[0,5] = -2*gamma*a
    expected_residual[0,10] = -2*gamma*a
    expected_residual[0,11] = -Ja
    expected_residual[0,12] = a*Ja
    zero(residual-expected_residual)
    # All such boundary points have the same monic-cubic root label.
    zero(root-((X-u+3*rho)*J-2*lam*(gamma*X)))

    Pa = changed(boundary,{a:sp.Integer(1),b:sp.Integer(0),c:sp.Integer(0)})
    zero(Pa[:2,:])
    print('all projective boundary charts and root assignments PASS',flush=True)

    # Complete low-degree D3: no generic specialization argument.
    zero(L[[1,3],[1,3]].det().subs(e,0)+d**2)
    zero(Pa[[2,3],[1,2]].det()+1)
    zero(b_one[[0,2],[0,2]].det()-1)
    # On c=1 rank <=1 forces the same candidate above; N5 forces lambda=0.
    Pc_schur = changed(bad_candidate,{lam:sp.Integer(0)})
    zero(Pc_schur)
    print('complete low-degree D3 empty/lambda-zero singleton PASS',flush=True)

    return dict(
        scope='Cuspidal j=1,d=2, surviving (3,1) cluster, trace reduced and centered, j12=1',
        parameters=['gamma','j11','j21','lambda','rho'],
        all_parameters_affine=True,
        rho_zero_and_lambda_zero_retained=True,
        original_frames_reconstructed=True,
        original_linear_shape=list(frames[1]['operator'].shape),
        original_quadratic_shape=list(frames[2]['operator'].shape),
        complete_frame_ranks=[16,36],
        affine_schur_pivot_determinant=1,
        cubic=str(sp.factor(root)),
        cubic_leading_coefficient=1,
        boundary=['P_a','P_lambda=(-lambda*rho:0:1:0:0)',
                  'P_X=(X:1:0:0:0), X^2-2*j11*X-j21=gamma*X=0'],
        low_D3='empty if lambda!=0; {P_c} if lambda=0 (reduced support)',
        support_bounds=dict(curve_free=5,line=7,extra_two_lines=8,conic=10),
        curves_verified_in_all_original_Schur_columns=True,
        support_containment_not_a_global_determinantal_ideal_equality=True,
        no_numerical_fixture_used=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args = parser.parse_args()
    result = verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
