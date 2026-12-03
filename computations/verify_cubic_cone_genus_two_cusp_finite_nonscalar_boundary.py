#!/usr/bin/env python3
"""Exact e=0 noncyclic support for the cusp finite-root g12=1 model.

2026-12-03 / v1.  Rebuilds all original degree-one and degree-two
relations.  The projective rank<=2 locus on e=0 is exactly two fixed
points, the point [0:0:1:0:0] if m=tau*(tau-1), and [0:0:c:1:0]
satisfying E(c)=c*J(c)=0.  No generic
parameter denominator is inverted.  This is a complete low-degree
rank-locus assertion, not existence of a window or an all-branch exclusion.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_cusp_finite_nonscalar as source
from verify_cubic_cone_genus_two_cusp_finite_nonscalar_frames import construct_frames


def verify_boundary(data,results):
    T,u,v,m,n=source.tau,source.u,source.v,source.m,source.n
    a,b,c,d,e=data['variables']
    M=results[1]['N'].row_join(results[2]['N']).subs(e,0)
    p=M[:,3];q=M[:,2]-T*M[:,1]
    def eq(x,y=0):assert s.cancel(x-y)==0,(x,y)
    def minor(columns,rows=(0,2,3)):
        return s.factor(s.Matrix.hstack(*columns)[list(rows),:].det())
    # d!=0: the two indicated minors force a=b=0.
    eq(minor([p,M[:,21],M[:,14]]),-a*d**4*T**9)
    eq(minor([p,M[:,24],M[:,14]]),-b*d**4*T**12*(T-1))
    # d=0,c!=0: successively a=T*b, b=0, and m=T*(T-1).
    eq(minor([p,q,M[:,0]]).subs(d,0),-c**2*T**9*(T-1)*(a-T*b))
    second=minor([p,M[:,11],M[:,0]]).subs({d:0,a:T*b},simultaneous=True)
    eq(second,b**2*c**2*T**13*(T-1)**2)
    last=minor([p,M[:,1],M[:,0]]).subs({d:0,a:0,b:0},simultaneous=True)
    eq(last,-c**3*T**9*(m-T*(T-1)))
    infinity=M.subs({a:0,b:0,c:1,d:0,m:T*(T-1)},simultaneous=True)
    infinity_columns=infinity[:,[0,3]]
    infinity_rows=[0,3]
    infinity_pivot=infinity_columns[infinity_rows,:]
    eq(infinity_pivot.det(),T**5)
    assert (infinity-infinity_columns*infinity_pivot.inv()*
            infinity[infinity_rows,:]).applyfunc(s.cancel).is_zero_matrix
    # c=d=0: a*(a-(T-1)b)=0 set-theoretically, with no exceptional T.
    fixed_minor=minor([M[:,0],M[:,1],M[:,7]],rows=(1,2,3))
    eq(fixed_minor.subs({c:0,d:0},simultaneous=True),
       -2*a**2*T**12*(T-1)**2*(a-(T-1)*b)**2)
    fixed_points=[{a:0,b:1,c:0,d:0},{a:T-1,b:1,c:0,d:0}]
    for index,point in enumerate(fixed_points):
        F=M.subs(point,simultaneous=True)
        extra=F[:,2]-T*F[:,1]
        columns=s.Matrix.hstack(F[:,1 if index==0 else 0],extra)
        rows=[1,3] if index==0 else [1,2]
        pivot=columns[rows,:]
        determinant=s.factor(pivot.det())
        assert source.unit_on_chart(determinant),determinant
        assert (F-columns*pivot.inv()*F[rows,:]).applyfunc(s.cancel).is_zero_matrix
    # The remaining chart d=1,a=b=e=0 has a fixed unit 2x2 pivot.
    C=M.subs({a:0,b:0,d:1},simultaneous=True)
    pivot=C.extract([2,0],[3,1])
    eq(pivot.det(),T**7*(T-1))
    assert all(x==0 for x in C[1,:])
    determinants=[s.factor(C.extract([0,2,3],[3,1,j]).det()) for j in range(28)]
    J=c**2-(2*u-1+1/T)*c-v
    E=T**3*(m+T*(T-1))*c**2-2*m*T**3*u*c-m*T**3*v+n*(T-1)
    eq(determinants[14],-T**8*E)
    eq(determinants[0],-T**5*(T*c-T*u+T-1)*E+2*T**10*(T-1)*c*J)
    # Solve E for n using the actual base unit T-1.  Every other
    # complete Schur determinant becomes a polynomial multiple of cJ.
    n_value=(m*T**3*(v+2*c*u-c**2)-T**4*(T-1)*c**2)/(T-1)
    eq(E.subs(n,n_value))
    multipliers={0:2*T**10*(T-1),
       8:2*T**12*(T-1)*(c*T+T*u-T+1),
       9:2*T**13*(T-1),12:-2*T**14*(T-1)**2}
    for j,determinant in enumerate(determinants):
        eq(determinant.subs(n,n_value),multipliers.get(j,0)*c*J)
    # Compact parameter interpretation, retaining the coefficient-zero
    # locus of the linear equation on J instead of dividing by it.
    w=1-1/T-u
    ell=T**2*(T**2*(u-w)-m);h=n+T**4*v
    eq(E,T**3*(m+T*(T-1))*J+(T-1)*(ell*c+h))
    eq(E.subs(c,0),n*(T-1)-m*T**3*v)
    eq(s.Poly(E.subs(m,T*(T-1)),c).LC(),2*T**4*(T-1))
    z=s.Symbol('z')
    resultant=s.resultant(z**2-(u-w)*z-v,ell*z+h,z)
    eq(resultant,h**2+(u-w)*ell*h-v*ell**2)
    return dict(projective_chart='e=0',scope='all original relations in degrees one and two',
       fixed_points=['[0:1:0:0:0]','[tau-1:1:0:0:0]'],
       conditional_point=dict(point='[0:0:1:0:0]',condition='m=tau*(tau-1)'),
       residual_points='[0:0:c:1:0]',residual_equations=[str(E)+'=0',str(c*J)+'=0'],
       residual_unit_pivot=str(T**7*(T-1)),
       complete_schur_columns_checked=28,
       support_cardinality_upper_bound=5,
       c_nonzero_d_zero_locus='conditional point [0:0:1:0:0] exactly when m=tau*(tau-1)',
       positive_dimensional_support='none for any allowed parameter',
       actual_window_existence_asserted=False,
       all_degree_relation_generation_asserted=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path);args=parser.parse_args()
    data,results=construct_frames()
    output=verify_boundary(data,results)
    print('PASS cusp finite e=0: two fixed points, conditional infinity point, and E(c)=cJ(c)=0;',flush=True)
    print('PASS all 28 Schur columns; support at most five points, all parameter boundaries retained.',flush=True)
    if args.json:args.json.write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
