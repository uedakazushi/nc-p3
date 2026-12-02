#!/usr/bin/env python3
"""Exact quartic certificates for the moving-tau ramified scalar model.

2026-12-03 / v2.  Polynomial identities in five independent constants,
two selected 9x9 coefficient minors, and the rho=0 extra cubic.  A shared
constructor also allows independent shift q and multiplier m, verifying
the general residual-root formulas without dividing by q, m or rho.  These
verify independence modulo F*S_1 and the rank-three syzygy certificates;
they do not assert unconditional independence of projection remainders.
Run beside cubic_cone_genus_two_ramified_moving_tau.py.  Requires SymPy.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_moving_tau import model as moving_model


def generic_quartics(*, shift=0, multiplier=1):
    """The fifth coordinate e denotes the shifted E in the general-root chart.

    Set shift=J(J+1)/n^2 and multiplier=2J+1 for that chart.  The default
    shift=0, multiplier=1 retains the original moving-tau certificates.
    No relation between the two parameters is needed by the identities.
    """
    q,m=map(s.sympify,(shift,multiplier))
    a,b,c,d,e=s.symbols('a b c d e')
    n,rho,sigma,eta,zeta=s.symbols('n rho sigma eta zeta')
    variables=(a,b,c,d,e)
    constants=(n,rho,sigma,eta,zeta)
    F=a*d**2+b*c**2
    shifted_a=a-q*b
    ell=n*rho*shifted_a-sigma*e
    K=n**2*shifted_a**2-m**2*a*b-n*eta*shifted_a*e+zeta*e**2
    J=e*ell
    M=2*n*shifted_a-eta*e
    H=M*d+rho*b*e
    G=s.Matrix([
        d**2*K+b*d*J+m*b*c*H,
        c*d*K+b*c*J-m*a*d*H,
        c**2*K-a*d*J-m*a*c*H,
        -ell*(d*K+b*J)-m**2*rho*a*b*H+m*b*c*(rho*K-ell*M),
    ])
    A=s.Matrix([[-c,d,0,0],[a,0,b,0],[0,-c,d,0],
                [m*rho*a,ell,0,c],[ell,-m*rho*b,0,d]])
    quotients=s.Matrix([-m*H,K,-J,m*(rho*K-ell*M),0])
    return {'variables':variables,'constants':constants,'F':F,'ell':ell,
            'K':K,'J':J,'M':M,'H':H,'quartics':G,
            'syzygies':A,'quotients':quotients,
            'shift':q,'multiplier':m,'shifted_a':shifted_a}


def verify_generic(data):
    a,b,c,d,e=data['variables']
    n,rho,sigma,eta,zeta=data['constants']
    F,G,A=data['F'],data['quartics'],data['syzygies']
    K,J,H=data['K'],data['J'],data['H']
    m=data['multiplier'];r=m*rho
    # Direct polynomial identities; no division by a parameter.
    assert (A*G-F*data['quotients']).applyfunc(s.expand).is_zero_matrix
    # The normalization formula used by the moving source constructor
    # implies all four quartics, with no parameter division.
    v=s.symbols('v')
    normalize={a:-b*v**2,c:d*v}
    h=(d*K+b*J+m*b*H*v).subs(normalize,simultaneous=True)
    factors=[d,d*v,d*v**2,r*b*v-data['ell'].subs(normalize)]
    for value,factor in zip(G,factors):
        assert s.expand(value.subs(normalize,simultaneous=True)-factor*h)==0

    # Upper-left identity and zero upper-right block in both 9x9 minors.
    rows=[x*F for x in data['variables']]+list(G)
    polys=[s.Poly(s.expand(q),*data['variables']) for q in rows]
    first=(a*b*c**2,b**2*c**2,b*c**3,a*d**3,a*d**2*e)
    open_columns=first+(b**2*c*e,a**2*c*d,a**2*c**2,a**3*d)
    special_columns=first+(d**2*e**2,a**2*c*d,a**2*c**2,a**2*d*e)

    def coefficient_minor(columns,substitution):
        matrix=s.Matrix([[p.coeff_monomial(mon).subs(substitution)
                          for mon in columns] for p in polys])
        assert matrix[:5,:5]==s.eye(5)
        assert matrix[:5,5:]==s.zeros(5,4)
        return s.factor(matrix.det())

    open_minor=coefficient_minor(open_columns,{})
    special_minor=coefficient_minor(special_columns,{rho:0})
    assert s.expand(open_minor+m*n**7*rho**2)==0
    assert s.expand(special_minor-n**6*sigma*zeta)==0

    ca,cb,cc,cd,ce=s.symbols('A B C D E')
    centre=(ca,cb,cc,cd,ce)
    centre_map=dict(zip(data['variables'],centre))
    ell=data['ell'];ell_c=ell.subs(centre_map,simultaneous=True)
    left=s.Matrix([[-ell_c,-r*cd,r*cb,cd,-cc]])
    assert (left*A.subs(centre_map,simultaneous=True)).applyfunc(s.expand).is_zero_matrix
    syzygy=s.Matrix([[ell_c*c-cc*ell,
                       cd*ell+r*cc*b-r*cb*c-ell_c*d,
                       r*(cb*d-cd*b),cd*c-cc*d]])
    assert (syzygy-left*A).applyfunc(s.expand).is_zero_matrix
    # Coefficients with respect to the independent forms ell,b,c,d.
    coefficient_matrix=s.Matrix([
        [-cc,0,ell_c,0],
        [cd,r*cc,-r*cb,-ell_c],
        [0,-r*cd,0,r*cb],
        [0,0,cd,-cc],
    ])
    assert (coefficient_matrix*s.Matrix([ell,b,c,d])
            -syzygy.T).applyfunc(s.expand).is_zero_matrix
    assert s.expand(coefficient_matrix.det())==0
    minor_c=s.factor(coefficient_matrix.extract([0,1,3],[0,1,3]).det())
    minor_d=s.factor(coefficient_matrix.extract([1,2,3],[0,1,2]).det())
    assert s.expand(minor_c-r*cc**3)==0
    assert s.expand(minor_d+r*cd**3)==0
    return {
        'generic_cubic_quartic_syzygy_identities':'PASS',
        'shift':str(data['shift']),'multiplier':str(m),
        'row_order':['aF','bF','cF','dF','eF','G0','G1','G2','G3'],
        'rho_nonzero_columns':[str(q) for q in open_columns],
        'rho_nonzero_minor':str(open_minor),
        'rho_zero_columns':[str(q) for q in special_columns],
        'rho_zero_minor':str(special_minor),
        'quartic_independence_conditions':'n*multiplier*rho != 0, or rho=0 and n*sigma*zeta != 0',
        'syzygy_four_minor':'0',
        'syzygy_three_minors':[str(minor_c),str(minor_d)],
        'rank_three_conditions':'n*multiplier*rho != 0 and F(centre) != 0',
        'sigma_nonzero_needed_on_rho_open':False,
    }


def verify_exception(data):
    assert data['shift']==0 and data['multiplier']==1
    a,b,c,d,e=data['variables']
    n,rho,sigma,eta,zeta=data['constants']
    F,G,K,M=data['F'],data['quartics'],data['K'],data['M']
    P=d*K-sigma*b*e**2+b*c*M
    special_G=G.subs(rho,0)
    assert s.expand(special_G[0]-d*P)==0
    assert s.expand(special_G[1]-(c*P-M*F))==0
    assert s.expand(special_G[3]-sigma*e*P)==0
    assert s.expand(c**2*P-(c*M-sigma*e**2)*F-d*special_G[2])==0
    assert s.expand(a*d*P-K*F+b*special_G[2])==0

    original=moving_model('cusp',tau=-s.Rational(1,5),parameter=3,verify=True)
    expected=(s.Rational(1,25),s.Integer(0),s.Rational(72,125),
              -s.Rational(2,5),s.Rational(1,25))
    assert original['constants']==expected
    constant_map=dict(zip(data['constants'],original['constants']))
    original_map=dict(zip(data['variables'],original['adapted_inputs']))
    specialized_P=s.expand(P.subs(constant_map,simultaneous=True))
    assert s.factor(specialized_P.subs(original_map,simultaneous=True))==0
    assert s.factor(F.subs(original_map,simultaneous=True))==0
    for quartic in G:
        specialized=quartic.subs(constant_map,simultaneous=True)
        assert s.factor(specialized.subs(original_map,simultaneous=True))==0
    integer_P=s.expand(625*specialized_P)
    assert integer_P==a**2*d+50*a*b*c-625*a*b*d+10*a*d*e+250*b*c*e-360*b*e**2+25*d*e**2
    assert s.Poly(F,*data['variables']).coeff_monomial(a**2*d)==0
    assert s.Poly(specialized_P,*data['variables']).coeff_monomial(a**2*d)==s.Rational(1,625)
    return {
        'kind':'cusp','tau':'-1/5','lambda':'3',
        'constants_n_rho_sigma_eta_zeta':[str(q) for q in expected],
        'rho_zero_cubic_and_syzygy_identities':'PASS',
        'original_input_cubic_and_quartic_substitutions':'PASS',
        '625_times_second_cubic':str(integer_P),
        'independent_cubic_witness_monomial':'a^2*d',
        'second_cubic_coefficient':'1/625','first_cubic_coefficient':'0',
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    data=generic_quartics()
    q,m=s.symbols('q m')
    general=generic_quartics(shift=q,multiplier=m)
    result={'date':'2026-12-03','version':2,
            'generic':verify_generic(data),'exception':verify_exception(data),
            'general_residual_roots':verify_generic(general),
            'general_root_coordinate_convention':
                'e means E=e_J-J(J+1)b/n; q=J(J+1)/n^2 and m=2J+1. '
                'The checker treats q,m as independent, without the specialization relation m^2-4n^2q=1.',
            'scope':'Exact algebraic certificates for quartic independence, '
                    'linear syzygies with arbitrary residual-root shift, and the exceptional second cubic; '
                    'no unconditional projection-remainder rank assertion.'}
    if args.json:
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: moving-tau and general-root quartics, exact coefficient minors, rank-three syzygies, and rho-zero cubic.')


if __name__=='__main__':
    main()
