#!/usr/bin/env python3
"""Nodal scalar inputs with a moving double-centre parameter r.

2026-12-03 / v2. The polarized direction space <1+t^3,t,t^2> is fixed.
r!=0, lambda!=0,+/-1, tau=r/lambda^2, and finite distinct residual
roots J,J+1.  No equation r^3=1 is imposed.  This file constructs exact
H5 and proves the complete cubic-relation stratification, including the
intersection 2J+1=0, lambda=-r^3.  All selected determinants are recomputed
from the original inputs over polynomial rings over QQ.  No samples,
cached matrices, kernel files or certificates are read.  Requires SymPy.
The optional --compare-fixed-r check also uses the canonical r=1 module.
This does not assert a source-fibre bound or an all-centre exclusion.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s

RPAR,LAM,ROOT_SHIFT=s.symbols('r lambda J')
SOURCE_VARIABLES=s.symbols('t U V')

# Zero-based ordered row/column indices in cubic_operator(model()).
# The same 33-by-33 set 'symmetric' works on m=0 and on rho=0,J(J+1)!=0.
# One further fixed set works at BOTH remaining values J=0 and J=-1.
CUBIC_MINOR_INDICES={
    'generic':{
        'rows':[0,4,9,15,55,52,48,1,53,3,2,5,49,50,6,32,42,46,41,43,47,
                10,33,8,38,11,17,45,37,7,14,12,21,19],
        'columns':[25,26,28,31,22,17,15,9,20,0,2,10,16,12,3,1,6,7,5,27,
                   29,32,11,4,13,21,23,18,8,30,14,24,34,33]},
    'symmetric':{
        'rows':[0,4,9,53,15,55,49,52,48,1,5,3,2,42,50,6,32,46,41,22,10,
                16,45,28,44,17,7,8,12,13,14,19,21],
        'columns':[25,26,28,20,31,22,16,17,15,9,10,0,2,6,12,3,1,7,5,32,
                   27,29,21,23,18,13,11,4,8,30,14,24,34]},
    'rho_endpoints':{
        'rows':[0,4,9,15,22,28,34,1,16,3,2,23,5,29,10,24,17,7,6,12,11,
                18,43,53,35,47,33,46,30,13,38,19,8],
        'columns':[25,26,28,31,22,17,15,9,20,0,2,16,10,18,12,5,7,4,3,1,
                   6,8,27,32,23,29,11,21,24,14,13,34,30]},
}


def model(r=RPAR,parameter=LAM,root_shift=ROOT_SHIFT,verify=True):
    r,l,J=map(s.sympify,(r,parameter,root_shift))
    if r==0 or l in (0,1,-1):
        raise ValueError('The finite distinct-centre chart requires r!=0 and lambda!=0,+/-1.')
    tau=r/l**2;n=tau;m=2*J+1;j=J*(J+1)
    t,U,V=SOURCE_VARIABLES
    common=s.factor((t-r)*(t-tau)*(l*t+1/(r*tau)))
    inputs=[(tau-t)*U**2,t**2*(t-tau)*V**2,common*U*V,t*common*V**2,
            -tau*(t-r)*U**2+m*t*(t-r)*U*V-j*(tau-r)*t**2*V**2/tau]
    inputs=list(map(s.factor,inputs))
    old_kernel=[(t-r)*U,(1+t**3)*V,t*V,t**2*V]
    old=s.symbols('A0 A1 b0 b1 b2 b3 d0 d1 d2 d3')
    A=old[0]+old[1]*t
    bb=sum(old[2+i]*t**i for i in range(4));dd=sum(old[6+i]*t**i for i in range(4))
    conditions=[old[5]-l*old[2],old[9]-l*old[6],bb.subs(t,r),
                bb.subs(t,tau)+m*A.subs(t,tau),tau*dd.subs(t,tau)-j*A.subs(t,tau)]
    constraints=s.Matrix(conditions).jacobian(old)
    columns=[3,4,5,7,9]
    constraint_minor=s.factor(constraints[:,columns].det())
    frame_monomials=[U**2,t*U**2,U*V,t*V**2,t**3*V**2]
    frame=s.Matrix([[s.Poly(g,t,U,V).coeff_monomial(mon) for g in inputs]
                    for mon in frame_monomials])
    frame_minor=s.factor(frame.det())

    a,b,c,d,e,v=s.symbols('a b c d e v');variables=(a,b,c,d,e)
    rho=s.factor((tau-r)*(l*r+1/(r*tau))/r)
    sigma=s.factor((tau-r)*(l*tau+1/(r*tau))/r)
    eta=(r+tau)/r;zeta=tau/r
    constants=tuple(map(s.factor,(n,rho,sigma,eta,zeta)))
    aa=a-j*b/n**2;E=e-j*b/n
    ell=n*rho*aa-sigma*E
    K=n*n*aa*aa-m*m*a*b-n*eta*aa*E+zeta*E*E
    B=(2*n*aa-eta*E)*d+rho*b*E
    F=a*d*d+b*c*c
    H=d*K+b*E*ell+m*b*B*v
    w=m*v-n*v*v-j/n
    normalized=b*b*d*w*w+E*b*w*(rho*b-eta*d)+E*E*(zeta*d-sigma*b)
    if verify:
        assert s.factor(constraint_minor-r*tau**3*(r-tau))==0
        assert s.factor(frame_minor-tau*(tau-r))==0
        for g in inputs:
            poly=s.Poly(g,t,U,V)
            values=[poly.coeff_monomial(t**i*U**2) for i in range(2)]
            values += [poly.coeff_monomial(t**i*U*V) for i in range(4)]
            values += [poly.coeff_monomial(t**(i+1)*V**2) for i in range(4)]
            assert (constraints*s.Matrix(values)).applyfunc(s.factor).is_zero_matrix
        sub=dict(zip(variables,inputs))
        assert s.factor(F.subs(sub,simultaneous=True))==0
        assert s.factor(inputs[2]*t*V-inputs[3]*U)==0
        assert s.factor(normalized.subs(sub,simultaneous=True).subs(v,U/(t*V)))==0
        assert s.factor(H.subs(sub,simultaneous=True).subs(v,U/(t*V)))==0
        assert s.cancel(s.rem(s.together(normalized-H),v*v+a/b,v))==0
        assert s.factor(rho-(1-l*l)*(r**3+l)/(l*r*r))==0
        assert s.factor(sigma-(1-l*l)*(r**3+l**3)/(l**3*r*r))==0
    return {'r':r,'parameter':l,'root_shift':J,'tau':tau,'weight':1,
            'source_variables':(t,U,V),'variables':variables,'normalization_variable':v,
            'inputs':inputs,'old_kernel':old_kernel,'constraints':constraints,
            'constraint_columns':columns,'constraint_minor':constraint_minor,
            'frame_monomials':frame_monomials,'frame_minor':frame_minor,
            'constants':constants,'F':F,'H':H,'normalization_h':normalized,
            'A_shifted':aa,'E_shifted':E,'K':K,'ell':ell,'B':B,
            'excluded':r*l*(l-1)*(l+1)}


def cubic_operator(data):
    """Original cubic substitution matrix with one invertible denominator.

    Columns: lexicographic triples 0<=i<=j<=k<=4 for (a,b,c,d,e).
    Rows: lexicographically sorted exponent triples of (t,U,V) occurring
    in the generic products.  Specialization is performed AFTER this
    generic matrix is built, so zero rows retain their original indices.
    """
    triples=list(combinations_with_replacement(range(5),3))
    source=data['source_variables'];inputs=data['inputs']
    polynomials=[];monomials=set()
    for triple in triples:
        poly=s.Poly(s.expand(s.prod(inputs[i] for i in triple)),*source)
        polynomials.append(poly.as_dict());monomials.update(poly.monoms())
    monomials=sorted(monomials)
    matrix=s.Matrix([[poly.get(mon,0) for poly in polynomials] for mon in monomials])
    denominator=s.lcm([s.denom(q) for q in matrix])
    matrix=(denominator*matrix).applyfunc(s.cancel)
    return matrix,triples,monomials,denominator


def coefficient_vector(poly,variables,triples):
    poly=s.Poly(s.expand(poly),*variables)
    return s.Matrix([poly.coeff_monomial(s.prod(variables[i] for i in triple))
                     for triple in triples])


def checked_minor(matrix,key,parameters,expected,substitution=None):
    """Recompute a fixed determinant, without parameter-dependent pivots."""
    indices=CUBIC_MINOR_INDICES[key]
    selected=matrix.extract(indices['rows'],indices['columns'])
    if substitution:selected=selected.subs(substitution)
    actual=selected.to_DM().convert_to(s.QQ.poly_ring(*parameters)).det().as_expr()
    assert s.expand(actual-expected)==0
    return {'indices':key,'size':selected.rows,'rows':indices['rows'],
            'columns':indices['columns'],'determinant':str(s.factor(expected)),
            'original_matrix_determinant':'PASS'}


def verify_cubic_strata(data):
    r,l,J=RPAR,LAM,ROOT_SHIFT;m=2*J+1
    matrix,triples,monomials,denominator=cubic_operator(data)
    assert matrix.shape==(58,35)
    assert s.expand(denominator-l**6*r**6)==0
    Y=data['variables'];a,b,c,d,e=Y;v=data['normalization_variable']
    vf=coefficient_vector(data['F'],Y,triples)
    assert (matrix*vf).applyfunc(s.cancel).is_zero_matrix
    generic=checked_minor(matrix,'generic',(r,l,J),
            -l**137*r**244*m**2*(l-1)**19*(l+1)**19*(l+r**3))

    # Rank <=33 on each exceptional branch follows from two ORIGINAL
    # cubic kernel vectors; independence uses the a^2*d coefficient n^2.
    half={J:-s.Rational(1,2)};rho_zero={l:-r**3}
    n,rho,sigma,eta,zeta=data['constants']
    H0=s.cancel(data['H'].subs(half))
    assert not H0.has(v)
    E=data['E_shifted'];aa=data['A_shifted']
    Hrho=s.cancel((d*data['K']+b*E*data['ell']
                  +m*b*c*(2*n*aa-eta*E)).subs(rho_zero))
    for substitution,extra in ((half,H0),(rho_zero,Hrho)):
        vector=coefficient_vector(extra,Y,triples)
        assert (matrix.subs(substitution)*vector).applyfunc(s.cancel).is_zero_matrix
        leading=s.Poly(extra,*Y).coeff_monomial(a*a*d)
        assert s.cancel(leading-n.subs(substitution)**2)==0
    assert s.cancel(H0.subs(rho_zero)-Hrho.subs(half))==0

    symmetric=checked_minor(matrix,'symmetric',(r,l),
            l**145*r**230*(l-1)**19*(l+1)**19/s.Integer(16384),half)
    rho_general=checked_minor(matrix,'symmetric',(r,J),
            J**7*(J+1)**7*r**665*(r**6-1)**19,rho_zero)
    # This polynomial identity is valid for every J; we need its nonzero
    # values only at J=0,-1, since rho_general covers all other J.
    endpoint_polynomial=(-8*r**584*m**6*(r**6-1)**13*(3*J**2+3*J+1)
                         *(J*(J+1)*(r**6-5)-1))
    rho_endpoints=checked_minor(matrix,'rho_endpoints',(r,J),
            endpoint_polynomial,rho_zero)
    endpoint_value=8*r**584*(r**6-1)**13
    for value in (0,-1):
        assert s.expand(endpoint_polynomial.subs(J,value)-endpoint_value)==0
    # In particular the first rho minor is nonzero at the intersection;
    # no third independent cubic appears there.
    intersection=-r**665*(r**6-1)**19/s.Integer(16384)
    assert s.expand((J**7*(J+1)**7*r**665*(r**6-1)**19).subs(half)
                    -intersection)==0
    return {'matrix_shape':list(matrix.shape),'denominator':str(denominator),
            'row_order':'sorted generic exponent triples of (t,U,V)',
            'column_order':'combinations_with_replacement(range(5),3), variables a,b,c,d,e',
            'row_monomials':[list(mon) for mon in monomials],
            'generic':generic,'m_zero':symmetric,'rho_zero_J_not_zero_minus_one':rho_general,
            'rho_zero_endpoints':{**rho_endpoints,'J_values':[0,-1],
                 'both_specialized_determinants':str(endpoint_value)},
            'm_rho_zero_intersection_minor':str(intersection),
            'original_cubic_kernel_vectors_and_independence':'PASS',
            'dimensions':'dim I_3=1 if (2J+1)(lambda+r^3)!=0, and 2 otherwise',
            'all_allowed_parameters_and_intersections':'PASS'}


def compare_fixed_r(data):
    """Optional regression against the repository's independent r=1 model."""
    from cubic_cone_genus_two_ramified_residual_roots import model as fixed_r
    old=fixed_r('node',verify=False)
    assert all(s.factor(g.subs(RPAR,1)-h)==0 for g,h in zip(data['inputs'],old['inputs_J']))
    assert all(s.factor(g.subs(RPAR,1)-h)==0 for g,h in zip(data['constants'],old['constants']))
    assert all(s.factor(data[new].subs(RPAR,1)-old[previous])==0
               for new,previous in [('F','F_J'),('H','H_J'),('K','K_J'),('ell','ell_J'),('B','B_J')])
    return 'PASS'


def verify(check_fixed_r=False):
    data=model();r,l,J=RPAR,LAM,ROOT_SHIFT
    a,b,c,d,e=data['variables'];v=data['normalization_variable'];n=data['constants'][0]
    H0=s.cancel(data['H'].subs(J,-s.Rational(1,2)))
    assert not H0.has(v)
    assert s.cancel(s.Poly(H0,a,b,c,d,e).coeff_monomial(a*a*d)-n*n)==0
    E=data['E_shifted'];AA=data['A_shifted'];eta=data['constants'][3]
    Hrho=d*data['K']+b*E*data['ell']+(2*J+1)*b*c*(2*n*AA-eta*E)
    Hrho=s.cancel(Hrho.subs(l,-r**3))
    assert s.cancel(s.Poly(Hrho,a,b,c,d,e).coeff_monomial(a*a*d)-r**-10)==0
    specialized_inputs=[s.factor(g.subs(l,-r**3)) for g in data['inputs']]
    assert s.factor(Hrho.subs(dict(zip(data['variables'],specialized_inputs)),simultaneous=True))==0
    assert s.factor(data['constants'][1].subs(l,-r**3))==0
    assert s.factor(data['constants'][2].subs(l,-r**3)+(r**6-1)**2/r**8)==0
    result={'date':'2026-12-03','version':2,
            'domain':'r!=0, lambda!=0,+/-1, tau=r/lambda^2; all finite J',
            'input_dimension':5,'constraint_minor':str(data['constraint_minor']),
            'frame_minor':str(data['frame_minor']),
            'constants_n_rho_sigma_eta_zeta':[str(q) for q in data['constants']],
            'all_original_constraints_F_H':'PASS',
            'independent_second_cubic_branches':['2J+1=0','r^3+lambda=0'],
            'rho_zero_branch_domain':'r!=0, r^6!=1, lambda=-r^3, tau=r^-5',
            'rho_zero_sigma':'-(r^6-1)^2/r^8',
            'cubic_relation_stratification':verify_cubic_strata(data),
            'limits':'Exact H5 and complete cubic-ideal dimensions. Source-fibre/noncyclic bounds, all-centre exclusion and AS remain separate obligations.'}
    if check_fixed_r:result['r_one_all_coefficients_and_relations']=compare_fixed_r(data)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    parser.add_argument('--compare-fixed-r',action='store_true',
                        help='also compare r=1 with the canonical repository model')
    args=parser.parse_args();result=verify(args.compare_fixed_r)
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: moving-r nodal H5 and complete cubic-relation stratification, including all intersections.')


if __name__=='__main__':main()
