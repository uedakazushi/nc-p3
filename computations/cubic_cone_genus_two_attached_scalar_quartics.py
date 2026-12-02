#!/usr/bin/env python3
"""Four attached-scalar quartics and the rank-three remainder syzygy.

2026-12-03 / v1.  All coefficient identities are polynomial in j,s and
regular for every allowed r.  The four quartics are independent modulo
F*S1 whenever beta!=0; the odd-rank remainder argument additionally
uses s!=0 and F(C)!=0.  It applies to both node signs and the cusp.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp
from cubic_cone_genus_two_attached_scalar import model


def quartics(data,*,verify=True):
    a,b,c,d,e=data['variables']
    r,j,s=data['r'],data['constant'],data['jet']
    A=a+j*d
    if data['kind']=='node':
        lam=data['lambda']
        beta=1+lam*r**3
        K=r**3*(r*r*c*c+A*c+s*s*a*d)
        ell=r*beta*c+lam*r*r*A
        C0=r*r*(A+2*r*r*c)
        k0=r**5
    else:
        beta=sp.Integer(3)
        K=(c+A)**2+s*s*a*d
        ell=3*c+2*A
        C0=2*(c+A)
        k0=sp.Integer(1)
    J=-A*ell
    B=beta*d*A-e*C0
    H0=e*K+d*J
    F=data['F']
    G=[e*e*K+d*e*J+s*b*d*B,
       b*e*K+b*d*J+s*a*e*B,
       b*b*K+a*e*J+s*a*b*B,
       ell*H0+beta*s*s*a*d*B+s*b*d*(beta*K-ell*C0)]
    syzygy=sp.Matrix([[-b,e,0,0],[-a,0,d,0],[0,-b,e,0],
                      [-beta*s*a,-ell,0,b],[-ell,-beta*s*d,0,e]])
    rhs=sp.Matrix([s*B,-K,J,s*(ell*C0-beta*K),0])
    monomials=[a*a*e*e,a*b*e*e,a*c*e*e,a*d*e*e,a*e**3,
               c*c*e*e,b*c*c*e,b*b*c*c,c**3*e]
    coefficients=sp.Matrix([[sp.Poly(sp.expand(p),*data['variables']).coeff_monomial(m)
                              for m in monomials] for p in [x*F for x in data['variables']]+G])
    determinant=sp.factor(coefficients.det())
    ell0,d0,b0,e0=sp.symbols('ell_star d_star b_star e_star')
    T=sp.Matrix([[b0,0,-ell0,0],[-e0,beta*s*b0,-beta*s*d0,ell0],
                 [0,-beta*s*e0,0,beta*s*d0],[0,0,e0,-b0]])
    minor_b=sp.factor(T.extract([0,1,3],[0,1,3]).det())
    minor_e=sp.factor(T.extract([1,2,3],[0,1,2]).det())
    if verify:
        assert sp.expand(H0-data['H0'])==0
        assert sp.expand(s*d*B-data['H1'])==0
        substitution=dict(zip(data['variables'],data['inputs']))
        for polynomial in G:
            assert sp.factor(polynomial.subs(substitution,simultaneous=True))==0
        assert (syzygy*sp.Matrix(G)-F*rhs).applyfunc(sp.expand).is_zero_matrix
        assert sp.factor(determinant-k0**4*sp.diff(ell,c))==0
        assert sp.factor(T.det())==0
        assert sp.factor(minor_b+beta*s*b0**3)==0
        assert sp.factor(minor_e-beta*s*e0**3)==0
        # The left kernel at an arbitrary centre is checked without
        # assuming a nonzero coordinate there.
        a0,c0=sp.symbols('a_star c_star')
        centre={a:a0,b:b0,c:c0,d:d0,e:e0}
        ell_c=ell.subs(centre,simultaneous=True)
        left=sp.Matrix([[ell_c,-beta*s*e0,beta*s*d0,e0,-b0]])
        assert (left*syzygy.subs(centre,simultaneous=True)).applyfunc(sp.expand).is_zero_matrix
    return {'data':data,'A':A,'beta':beta,'K':K,'ell':ell,'C0':C0,'J':J,'B':B,
            'G':G,'syzygy':syzygy,'rhs':rhs,'coefficient_monomials':monomials,
            'independence_minor':determinant,'remainder_coefficient_matrix':T,
            'rank_three_minors':(minor_b,minor_e)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    results=[]
    for kind,sign in [('node',1),('node',-1),('cusp',1)]:
        data=model(kind,sign)
        result=quartics(data)
        results.append({'kind':kind,'sign':sign if kind=='node' else 0,
                        'beta':str(result['beta']),
                        'quartics_original_substitution':'PASS',
                        'five_linear_syzygies':'PASS',
                        'independence_minor':str(result['independence_minor']),
                        'rank_three_minors':list(map(str,result['rank_three_minors'])),
                        'domain':'s*beta!=0 and F(C)!=0 for the rank-three remainder statement; no condition on j'})
        print(f'PASS attached scalar quartics: {kind} sign {sign}, all coefficients and centre rank.',flush=True)
    if args.json:args.json.write_text(json.dumps({'date':'2026-12-03','version':1,'results':results},ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
