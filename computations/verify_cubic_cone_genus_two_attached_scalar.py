#!/usr/bin/env python3
"""Fresh exact certificates for the scalar attached (2,3)-jet model.

This verifies H5, complete linear/quadratic relation frames, the absence
of a common zero for all relation entries, source-generator upper bounds,
and the complete cubic-kernel stratification.  It does NOT prove the
noncyclic-support bound or exclusion of every actual centre.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_attached_scalar as a


def coefficient_minor(matrix, positions, variables):
    return sp.factor(sp.Matrix([[sp.diff(matrix[i,j],v) for v in variables]
                               for i,j in positions]).det())


def verify(kind,sign):
    data=a.model(kind,sign)
    r,j,s=data['r'],data['constant'],data['jet']
    A,B,C,D,E=data['variables']
    L=a.linear_relations(data)
    lin=a.relations(kind,1,sign)
    quad=a.relations(kind,2,sign)
    N=quad['matrix']
    if kind=='cusp' or sign==1:
        raw=data['adapted_linear']
        entry_minor=coefficient_minor(raw,[(0,0),(1,0),(1,1),(0,2),(3,3)],data['variables'])
        assert sp.expand(raw.extract([0,3],[0,2]).det()-B**2)==0
        assert sp.expand(raw.extract([0,3],[1,2]).det()+E**2)==0
        Q={A:0,B:0,C:1,D:0,E:0}
        column=12 if kind=='node' else 9
        actual=sp.factor(L.row_join(N).subs(Q).extract([1,2],[3,4+column]).det())
        expected=-r**8 if kind=='node' else 3
        assert sp.expand(actual-expected)==0
        source_witness={'point':'[0:0:1:0:0]','rows':[1,2],
                        'linear_column':3,'quadratic_column':column,'minor':str(actual)}
    else:
        entry_minor=coefficient_minor(L,[(3,2),(1,3),(2,2),(3,3),(0,1)],data['variables'])
        # If D=0, two explicit minors force E=B=0.
        assert sp.factor(L.subs(D,0).extract([0,2],[0,3]).det()-E**2*r**3)==0
        assert sp.factor(L.subs({D:0,E:0}).extract([0,3],[0,1]).det()-B**2*r**2)==0
        # The remaining nonzero R2 forces A+2r^2 C=0; its minor
        # with R1 is a unit times C^2(r^3+1).
        small=L.subs({D:0,E:0,B:0,A:-2*r*r*C})
        m=sp.factor(small.extract([2,3],[1,2]).det())
        assert sp.factor(m+8*C**2*r**4*(r**3+1))==0
        quadratic=sp.Matrix([r*r*(A*B-2*A*E*r*s+2*B*C*r*r+2*B*D*j),
                             A*A*r*r,-A*A*r**4,-A*(A+2*E*j*r*r)])
        substitution=dict(zip(data['variables'],data['inputs']))
        assert sp.factor(sum(quadratic[i].subs(substitution,simultaneous=True)*data['old_kernel'][i]
                             for i in range(4)))==0
        point={A:-2*r*r,B:0,C:1,D:0,E:0}
        minor=sp.factor(L[:,1].row_join(quadratic).subs(point).extract([1,2],[0,1]).det())
        reduced=sp.rem(sp.Poly(minor,r),sp.Poly(r**3+1,r)).as_expr()
        assert reduced==-24
        source_witness={'point':'[-2r^2:0:1:0:0], r^3=-1','rows':[1,2],
                        'linear_column':1,'quadratic':'explicit original relation','minor':str(reduced)}
    a._is_unit(entry_minor,data['parameters'],r)
    # At s=0 the possible point is retained; this checks the indicated
    # linear rank, not a lower bound for the full source-module fibre.
    retained=L.subs({A:-j,B:0,C:0,D:1,E:0,s:0})
    assert retained.rank()==1

    zero=a.model(kind,sign,constant=0,jet=0)
    result33=a._minor_from_seed(data,3,zero,input_only=True)
    op33,mons33,powers33,den33,rows33,cols33,square33,det33=result33
    det33=sp.factor(square33.domain.to_sympy(det33))
    expected33=sign*r**194 if kind=='node' else 8
    assert len(cols33)==33 and sp.expand(det33-expected33)==0
    a._is_unit(det33,data['parameters'],r)
    seed34=a.model(kind,sign,constant=0)
    result34=a._minor_from_seed(data,3,seed34,input_only=True)
    _,_,_,_,rows34,cols34,square34,det34=result34
    det34=sp.factor(square34.domain.to_sympy(det34))
    expected34=-r**202*s*s*(r**3+sign) if kind=='node' else -18*s*s
    assert len(cols34)==34 and sp.expand(det34-expected34)==0
    substitution=dict(zip(data['variables'],data['inputs']))
    second_zero=sp.expand(data['H0'].subs(s,0))
    sub_zero={x:g.subs(s,0) for x,g in substitution.items()}
    assert sp.factor(second_zero.subs(sub_zero,simultaneous=True))==0
    assert sp.Poly(second_zero,*data['variables']).coeff_monomial(C*C*E)==(r**5 if kind=='node' else 1)
    if kind=='node':
        shifted=A+j*D
        second_rho=r**3*E*C*C+r*E*shifted*C+r*s*s*A*D*E-sign*D*shifted**2-s*B*D*(2*r*r*C+shifted)
        substituted=sp.together(second_rho.subs(substitution,simultaneous=True))
        numerator=sp.fraction(substituted)[0]
        assert sp.rem(sp.Poly(numerator,r),sp.Poly(r**3+sign,r)).is_zero
        assert sp.Poly(second_rho,*data['variables']).coeff_monomial(C*C*E)==r**3
    else:
        second_rho=None
    return {'kind':kind,'sign':sign if kind=='node' else 0,
            'constraint_minor':str(data['constraint_minor']),
            'input_frame_minor':str(data['input_frame_minor']),
            'linear_original_minor':str(lin['certificate']['determinant']),
            'quadratic_original_minor':str(quad['certificate']['determinant']),
            'linear_dimension':4,'quadratic_dimension':24,
            'entry_span_minor':str(entry_minor),'source_witness':source_witness,
            'source_bound':'s!=0: mu<=2; s=0: {mu>=3} subset {[-j:0:0:1:0]}',
            'cubic_original_rank33_minor':str(det33),
            'cubic_original_rank34_minor':str(det34),
            'cubic_dimension':('1 if s(r^3+lambda)!=0; 2 otherwise' if kind=='node' else '1 if s!=0; 2 if s=0'),
            'second_cubic_s_zero':str(sp.factor(second_zero)),
            'second_cubic_rho_zero':str(sp.factor(second_rho)) if second_rho is not None else None,
            'scope':'The input model and these necessary obstructions are proved; all-centre exclusion and full noncyclic support are not claimed.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    results=[]
    for kind,sign in [('node',1),('node',-1),('cusp',1)]:
        results.append(verify(kind,sign))
        print(f'PASS attached scalar {kind} sign {sign}: H5, full relations, source bound, all cubic strata.',flush=True)
    output={'date':'2026-12-03','version':1,'results':results}
    if args.json:args.json.write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
