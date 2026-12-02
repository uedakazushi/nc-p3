#!/usr/bin/env python3
"""Uniform NC support certificates for all attached scalar H5 charts.

2026-12-03 / v2.  Fresh original degree-two operators and their complete
frames are reconstructed.  No cache, parameter sampling, or division by
j, s, or r^3+1 is used.  The only parameter localization is r!=0.

The proof uses genuine 3-minors after a recorded determinant-one change
of old-kernel basis.  On the plane b=e=0 we display 2-minors only together
with the exact identities making their a- and d-multiples 3-minors.
The negative nodal chart also uses the genuine input relation F=0.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
from itertools import combinations
import sympy as sp

from cubic_cone_genus_two_attached_scalar import relations,linear_relations


def exact_zero(value):
    assert sp.expand(value)==0,sp.factor(value)


def verify_one(kind):
    relation=relations(kind=kind,degree=2,sign=1)
    data=relation['data']
    rawL=linear_relations(data)
    P=data['adapted_kernel_change']
    exact_zero(P.det()-1)
    Q=P.T.inv()
    L=(Q*rawL).applyfunc(sp.factor)
    N=(Q*relation['matrix']).applyfunc(sp.factor)
    assert L==data['adapted_linear']
    a,b,c,d,e=data['variables']
    r,j,s=data['r'],data['constant'],data['jet']
    n=r**data['weight']
    A=a+j*d
    F=a*e**2-b**2*d

    # The complete linear rank<=2 locus is contained in B union D union
    # the root lines.  Outside B, b^2 or e^2 is nonzero, hence A=0.
    exact_zero(L.extract([0,2,3],[0,2,3]).det()-A*b**2)
    exact_zero(L.extract([0,2,3],[1,2,3]).det()+A*e**2)
    exact_zero(L.extract([0,1,3],[0,1,2]).det()+F)
    exact_zero(L.extract([0,1,3],[1,2,3]).det()-d*(n*c*e-s*b*d))

    # D={a=d=0}: first three linear columns span rows 0,3 whenever
    # (b,e)!=0.  Row 1/2 entries of each N column must then vanish.
    subD={a:0,d:0}
    LD=L.subs(subD)
    ND=N.subs(subD)
    for row in (1,2):
        for column in range(N.cols):
            v=ND[row,column]
            mat=sp.Matrix.hstack(LD[:,0],LD[:,2],ND[:,column])
            exact_zero(mat.extract([0,row,3],[0,1,2]).det()+b**2*v)
            mat=sp.Matrix.hstack(LD[:,1],LD[:,2],ND[:,column])
            exact_zero(mat.extract([0,row,3],[0,1,2]).det()-e**2*v)
    if kind=='cusp':
        exact_zero(ND[1,9]-3*c**2)
        exact_zero(ND[2,8]+3*(b**2-c*e+j*e**2))
        D_targets=[{'row':1,'column':9,'value':str(3*c**2)},
                   {'row':2,'column':8,'value':str(-3*(b**2-c*e+j*e**2))}]
    else:
        exact_zero(ND[1,12]+r**6*c**2)
        exact_zero(ND[2,8]+r**4*(b**2+j*e**2))
        D_targets=[{'row':1,'column':12,'value':str(-r**6*c**2)},
                   {'row':2,'column':8,'value':str(-r**4*(b**2+j*e**2))}]

    # B={b=e=0}: if (a,d)!=0, the first two linear columns generate
    # the row-1 direction.  The following wedge coefficients must vanish.
    subB={b:0,e:0}
    LB=L.subs(subB)
    NB=N.subs(subB)
    def wedge(column,i,k):
        return sp.expand(LB[i,3]*NB[k,column]-LB[k,3]*NB[i,column])
    B_columns=(0,8,9) if kind=='cusp' else (0,12,14)
    for column in B_columns:
        for i,k in combinations((0,2,3),2):
            z=wedge(column,i,k)
            rows=sorted([1,i,k])
            parity=-1 if i==2 else 1
            mat=sp.Matrix.hstack(LB[:,0],LB[:,3],NB[:,column])
            exact_zero(mat.extract(rows,[0,1,2]).det()-parity*a*z)
            mat=sp.Matrix.hstack(LB[:,1],LB[:,3],NB[:,column])
            exact_zero(mat.extract(rows,[0,1,2]).det()+parity*d*z)
    if kind=='cusp':
        T=2*A+3*c
        identities=[(8,0,2,9*d**2*s*A),
                    (0,0,2,-3*d*A*T),
                    (0,0,3,3*d*c*T-9*a*d**2*s**2)]
        for column,i,k,value in identities:
            exact_zero(wedge(column,i,k)-value)
        exact_zero(wedge(9,2,3).subs(d,0)-3*a**2*(2*a+3*c))
        boundary_data={'s_nonzero':'two root lines + Pc + Pbeta',
                       's_zero':'three concurrent lines + Pc',
                       'Pbeta':'[-3/2:0:1:0:0]',
                       'additional_line':'b=e=0, 2(a+jd)+3c=0'}
    else:
        q=r**3+1
        T=r*A+q*c
        identities=[(14,0,3,-d**2*r**2*s*A),
                    (0,0,2,d*A*(r**3*T-d*q**2*s**2)),
                    (0,0,3,-d*r**4*c*T-d**3*r**2*j*q*s**2)]
        for column,i,k,value in identities:
            exact_zero(wedge(column,i,k)-value)
        exact_zero(wedge(12,2,3).subs(d,0)+r**2*a**2*(r*a+q*c))
        boundary_data={'s_times_r3plus1_nonzero':'two root lines + Pc + Pbeta',
                       's_zero':'three concurrent lines + Pc',
                       'r3plus1_zero_all_s':'two root lines + a joining line containing Pc',
                       'Pbeta':'[-(r^3+1)/r:0:1:0:0]',
                       'additional_line_s0':'b=e=0, r(a+jd)+(r^3+1)c=0',
                       'additional_line_r3plus1_zero':'b=e=0, a+jd=0'}

    # Incidences used in the restriction-space counts are identities.
    root=sp.symbols('root')
    point={a:root**2,b:0,c:s*root/n,d:1,e:0,j:-root**2}
    exact_zero(A.subs(point,simultaneous=True))
    exact_zero((n**2*c**2+j*s**2*d**2).subs(point,simultaneous=True))
    Pj={a:-j,b:0,c:0,d:1,e:0}
    exact_zero(T.subs(Pj,simultaneous=True))

    cert=relation['certificate']
    assert cert['rank']==36
    assert cert['original_maximal_minor_recomputed']
    assert cert['complete_on_entire_parameter_chart']
    return {'kind':kind,'parameters':[str(x) for x in data['parameters']],
            'frame_rank':cert['rank'],'original_maximal_minor':str(cert['determinant']),
            'old_kernel_change_determinant':'1',
            'linear_rank_cover_original_minors':'PASS',
            'D_plane_entries_and_original_3minors':D_targets,
            'B_plane_wedges_times_a_d_are_original_3minors':'PASS',
            'B_plane_exact_polynomial_identities':'PASS',
            'parameter_localization':'r!=0 only; no j, s, or r^3+1 division',
            'support_strata':boundary_data,
            'projected_quadratic_condition_bound':8,
            'projected_cubic_condition_bound':11}


def verify_negative_node():
    relation=relations(kind='node',degree=2,sign=-1)
    data=relation['data']
    L=linear_relations(data)
    N=relation['matrix']
    a,b,c,d,e=data['variables']
    r,j,s=data['r'],data['constant'],data['jet']
    A=a+j*d
    q=r**3-1
    T=r*A+q*c
    F=data['F']
    delta=lambda rows,columns:sp.expand(L.extract(rows,columns).det())
    def mixed(rows,columns,column,substitution):
        mat=sp.Matrix.hstack(L[:,columns[0]],L[:,columns[1]],N[:,column])
        return sp.expand(mat.subs(substitution,simultaneous=True).extract(rows,[0,1,2]).det())

    # F vanishes on the source itself, not only in a matrix-rank locus.
    source=dict(zip(data['variables'],data['inputs']))
    exact_zero(F.subs(source,simultaneous=True))
    combination=(F+(4*r**3+1)/r**4*delta([0,1,2],[0,2,3])
                 +(3+2/r**3)*delta([0,1,3],[0,2,3])
                 -delta([0,2,3],[0,2,3])/r**2
                 -delta([0,1,3],[0,1,3])/r**4)
    exact_zero(combination-e**2*A)
    exact_zero(delta([0,1,3],[0,2,3])+r**2*d*(r*c*e-s*b*d))
    exact_zero(delta([0,2,3],[0,1,2]).subs({d:0,e:0})-r**2*a*b**2)

    # On D={a=d=0}, e!=0 is handled by two linear 3-minors;
    # e=0,b!=0 is excluded by a single original mixed 3-minor.
    subD={a:0,d:0}
    exact_zero(delta([0,2,3],[0,2,3]).subs(subD)+2*r**4*c*e**2)
    exact_zero(delta([0,2,3],[0,1,3]).subs({a:0,d:0,c:0})
               +2*r**5*e*(b**2+j*e**2))
    exact_zero(mixed([0,2,3],[0,1],6,{a:0,d:0,e:0})+2*r**6*b**4)

    # B={b=e=0}, with the A=0 and d=0 charts retained exactly.
    subB={b:0,e:0}
    exact_zero(delta([0,1,2],[1,2,3]).subs(subB)+4*d**2*r**3*s*A)
    exact_zero(delta([1,2,3],[1,2,3]).subs(subB)+4*d*r**4*A*T)
    exact_zero(mixed([0,1,2],[2,3],0,{b:0,e:0,a:-j*d})
               +d**2*r**5*q*(r**2*c**2+j*s**2*d**2))
    exact_zero(mixed([1,2,3],[1,2],12,{b:0,e:0,d:0})
               +a**3*r**4*(r*a+q*c))

    cert=relation['certificate']
    assert cert['rank']==36
    assert cert['original_maximal_minor_recomputed']
    assert cert['complete_on_entire_parameter_chart']
    return {'kind':'node','sign':-1,'parameters':[str(x) for x in data['parameters']],
            'frame_rank':cert['rank'],'original_maximal_minor':str(cert['determinant']),
            'source_relation_F':'PASS',
            'linear_rank_cover_with_F':'PASS: e^2(a+jd) is F plus four original minors with denominator r^4',
            'D_plane_original_linear_and_mixed_minors':'PASS',
            'B_plane_original_linear_and_mixed_minors':'PASS',
            'parameter_localization':'r!=0 only; no j, s, or r^3-1 division',
            'support_strata':{
                's_times_r3minus1_nonzero':'two root lines + Pc + Pbeta',
                's_zero':'three concurrent lines + Pc',
                'r3minus1_zero_all_s':'two root lines + a joining line containing Pc',
                'Pbeta':'[-(r^3-1)/r:0:1:0:0]',
                'additional_line_s0':'b=e=0, r(a+jd)+(r^3-1)c=0',
                'additional_line_r3minus1_zero':'b=e=0, a+jd=0'},
            'projected_quadratic_condition_bound':8,
            'projected_cubic_condition_bound':11}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    results=[]
    for kind in ('cusp','node'):
        results.append(verify_one(kind))
        print(f'PASS: {kind} attached scalar NC support, all parameters.',flush=True)
    results.append(verify_negative_node())
    print('PASS: node lambda=-1 attached scalar NC support, all parameters.',flush=True)
    result={'date':'2026-12-03','version':2,'charts':results,
            'scope':'node lambda=+/-1, finite r!=0; cusp scalar normalized r=1; all j,s including their zero strata'}
    if args.json:
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
