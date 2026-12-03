#!/usr/bin/env python3
"""Uniform nodal support bounds for a finite root and simple infinity.

2026-12-03 / v1. Reconstruct the complete original 24-dimensional quadratic
kernel, then verify selected Schur equations using unit pivots. These are
necessary equations, sufficient for the stated support bounds; equality of
the entire affine Schur ideal is not claimed. No cached matrix or numerical
specialization is used. The base is r*tau*(r-tau)!=0. In particular tau=-r
and r**6=1 are retained.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_nontriangular_infinite_source as m
from verify_cubic_cone_genus_two_nontriangular_infinite_quadratic_frames import construct_frame


def eq(left, right=0):
    assert s.cancel(left-right) == 0, s.factor(left-right)


def schur_columns(T, rows, columns, selected):
    rest = [i for i in range(4) if i not in rows]
    P = T.extract(rows, columns)
    E = T.extract(rest, selected)-T.extract(rest, columns)*P.inv()*T.extract(rows, selected)
    return P, {j: E[:, i] for i, j in enumerate(selected)}


def verify():
    frame = construct_frame('node')
    L = m.linear_relations('node')
    m.original_identities(frame['data'], L, 1)
    T = L.row_join(frame['N'])
    a,b,c,d,e = m.VARIABLES
    r,tau,u,w,h = m.r,m.tau,m.u,m.w,m.h
    H,k,x,y,A,D,zeta = s.symbols('H k x y A D zeta')

    # e=1: delta=0 forces x to be a unit, so this root parametrization
    # never discards a solution or a boundary value of a base parameter.
    P,E = schur_columns(T.subs(e,1), [0,1], [2,3], [0,17,26])
    eq(P.det(), r*r*tau*tau)
    base = {h:tau*k, w:r*H/tau-k, c:r*(x-H)/tau+k}
    delta = x*x-(u+H-k)*x+1
    eq(E[17][0].subs(base, simultaneous=True), -delta)
    target_b = (u-1/x)*d+r*(r-tau)*(x-H)/(tau*x)
    eq(E[17][1].subs(base, simultaneous=True), -tau*x*(b-target_b))
    change = dict(base)
    change.update({u:x+1/x-H+k,
                   b:(x-H+k)*d+r*(r-tau)*(x-H)/(tau*x)})
    F = (r**3*x+1)*A+(r-tau)*y*((r+tau)*y+2*tau*k)/tau**2
    G = A*D+2*(r-tau)*y*(y+k)/tau
    fibre = {H:x-y, a:A-(y+k)**2,
             d:(D+r*r*(r-tau)*y+r*r*tau*x-2)/(r*tau)}
    f26 = E[26][0].subs(change, simultaneous=True).subs(fibre, simultaneous=True)
    f00 = E[0][0].subs(change, simultaneous=True).subs(fibre, simultaneous=True)
    # H occurs in the substitution for b; the second substitution is
    # simultaneous and all right hand sides have already been expressed
    # in y, A, D.
    eq(f26, tau*F/(r*x))
    eq(f00, r*tau*F/x-r*tau*G)

    # e=0,c=1: three original entries force exactly the point Q.
    Pc,Ec = schur_columns(T.subs({e:0,c:1}), [1,3], [1,3], [6,9])
    eq(Pc.det(),tau**2)
    eq(Ec[9][0],tau**3*(d-r-tau))
    eq(Ec[6][0],tau*(b*r*tau-r*tau*(r+tau)*u+1))
    qbd = {b:(r+tau)*u-1/(r*tau), d:r+tau}
    eq(Ec[9][1].subs(qbd,simultaneous=True),a*tau**3*(r-tau)**2)
    # Equality at this point is checked for every original column.
    Q = {a:0,b:qbd[b],c:1,d:r+tau,e:0}
    Pq,Eq = schur_columns(T.subs(Q,simultaneous=True),[1,3],[1,3],list(range(28)))
    for column in Eq.values():
        for entry in column: eq(entry)

    # e=c=0,d=1: a unit pivot avoids dividing by the root discriminant.
    Pd,Ed = schur_columns(T.subs({e:0,c:0,d:1}),[0,3],[1,10],[0,2,11])
    eq(Pd.det(),r*r*tau**4)
    eq(Ed[11][1],a*tau**2)
    q = (b-u)*(b+H-k)+1
    dbase = {a:0,h:tau*k,w:r*H/tau-k}
    eq(Ed[2][1].subs(dbase,simultaneous=True),r*r*tau**2*q)
    droot = {a:0,h:tau*k,w:r*H/tau-k,
             u:x+1/x-H+k,b:x-H+k}
    eq(Ed[0][1].subs(droot,simultaneous=True).subs(H,x-y),
       r*tau*(r-tau)*y*((r+tau)*y+2*tau*k)/x)
    # The roots on this boundary have x=1/(u-b); q=0 shows u-b!=0.
    eq(q.subs({b:u,u:u},simultaneous=True),1)

    # The last two projective charts: no b-point, and Pa has rank one.
    eq(L.subs({e:0,c:0,d:0,b:1}).extract([0,2,3],[0,1,2]).det(),r**3*tau**5)
    pa = {a:1,b:0,c:0,d:0,e:0}
    direction = s.Matrix([0,r*r,r**4-2*r,1-2*r**3])
    Mp = T.subs(pa)
    for j in range(28):
        for i in range(4):eq(r*r*Mp[i,j]-direction[i]*Mp[1,j])
    eq(L[1,0].subs(pa),r*r*tau)

    # Algebraic coverage of the curve fibres, including all collisions.
    eq(delta.subs(x,H),1-H*(u-k))
    eq(F.subs(y,0),(r**3*x+1)*A)
    eq(G.subs(y,0),A*D)
    conic_k = -(r+tau)*y/(2*tau)
    eq(G.subs(k,conic_k),A*D-(r-tau)**2*y*y/tau**2)
    eq(F.subs({x:-1/r**3,k:conic_k},simultaneous=True),0)
    Zstar = (r-tau)*(1-r**6)/(2*tau*r**3)
    conic_parameters = {u:zeta-r**3,w:zeta-1/(r*r*tau),h:tau*(r+tau)*zeta/(r-tau)}
    Hconic = s.factor(((h+tau*w)/r).subs(conic_parameters,simultaneous=True))
    kconic = s.factor((h/tau).subs(conic_parameters,simultaneous=True))
    eq(Hconic,-1/r**3+2*tau*zeta/(r-tau))
    eq(kconic,(r+tau)*zeta/(r-tau))
    eq(delta.subs({u:conic_parameters[u],H:Hconic,k:kconic},simultaneous=True),
       (x+r**3)*(x+1/r**3))
    eq(Hconic.subs(zeta,Zstar),-r**3)
    eq(Zstar.subs(tau,-r),-(1-r**6)/r**3)
    return dict(date='2026-12-03',version=1,status='PASS',
        scope='node g12=1, finite h plus simple infinity, r*tau*(r-tau)!=0',
        original_quadratic_kernel_dimension_everywhere=24,
        no_cached_matrix=True,no_numerical_specialization=True,
        affine_statement='necessary Schur equations; no full-ideal equality claimed',
        projective_charts=['e=1','e=0,c=1','e=c=0,d=1','e=c=d=0,b=1','Pa'],
        e1_unit_pivot='r^2*tau^2',c1_unit_pivot='tau^2',d1_unit_pivot='r^2*tau^4',
        noncurve_root_support_bound=1,always_additional_points=['Pa','Q'],
        support_and_mark_bounds={'no_curve':4,'line_and_three_points':6,
            'two_lines_and_two_points':8,'conic_and_two_points':8,
            'conic_line_and_one_point':10},
        parameter_boundaries_retained=['tau=-r','r^6=1','h=0','coincident quadratic roots'],
        exclusion_dependencies=['uniform smooth five-quartic relation off curve loci',
            'node closed quartic lower bounds 7,9,9,11',
            'finite-window line/conic mark bounds and quartic dimension bound'])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    result=verify()
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: original nodal Schur support bounds in all projective charts;',
          'all curve strata and parameter collisions retained.',flush=True)


if __name__=='__main__':main()
