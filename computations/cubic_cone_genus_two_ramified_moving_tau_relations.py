#!/usr/bin/env python3
"""Exact relations and uniform source-fibre bound for moving tau scalars.

2026-12-03 / v1.  Works on the necessary scalar loci of the specified
ramified family: node tau=lambda^-2, lambda!=0,+/-1; cusp
lambda=(tau-1)/(2*tau), tau!=0,1.  All parameter values in these loci
are covered, including cusp tau=-1/5.  No window existence, all-centre
exclusion, self-duality sufficiency or all-degree AS assertion is made.
The relations are regenerated from the original four old-kernel sections
and the original five adapted inputs.  No scratch inputs are used.
"""
from __future__ import annotations
import argparse
import json
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_moving_tau import model, TAU, LAM
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel


def necessary_model(kind):
    if kind=='node':
        data=model(kind,LAM**-2,LAM,verify=False)
        return data,LAM,LAM*(LAM-1)*(LAM+1)
    if kind=='cusp':
        data=model(kind,TAU,(TAU-1)/(2*TAU),verify=False)
        return data,TAU,TAU*(TAU-1)
    raise ValueError('kind must be node or cusp')


def relations(kind,degree):
    """Return all degree-one or degree-two relations in a uniform frame."""
    data,parameter,excluded=necessary_model(kind)
    inputs=data['adapted_inputs']; old=data['old_kernel']
    source=data['source_variables']; variables=data['variables']
    powers=list(combinations_with_replacement(range(5),degree))
    monomials=set(); polynomials=[]
    for kernel in old:
        for indices in powers:
            value=kernel*s.prod(inputs[j] for j in indices)
            poly=s.Poly(s.expand(value),*source)
            polynomials.append(poly.as_dict()); monomials.update(poly.monoms())
    monomials=sorted(monomials)
    operator=s.Matrix([[poly.get(m,0) for poly in polynomials] for m in monomials])
    denominator=s.lcm([s.denom(q) for q in operator])
    for factor,multiplicity in s.factor_list(denominator,parameter)[1]:
        assert s.rem(excluded,factor,parameter)==0
    operator=(denominator*operator).applyfunc(s.cancel)
    certificate={}
    frame=polynomial_kernel(operator,(parameter,),certificate=certificate)
    assert certificate['rank']==(16 if degree==1 else 36)
    assert frame.rows==(4 if degree==1 else 24)
    # Every free-coordinate factor is a unit in the specified parameter chart;
    # hence these are full frames in every special fibre, not just generically.
    for value in [certificate['determinant']]+certificate['free_coordinates']:
        factors=s.factor_list(value,parameter)[1]
        for factor,multiplicity in factors:
            assert s.rem(excluded,factor,parameter)==0
    selected=operator.extract(certificate['rows'],certificate['columns'])
    actual=selected.to_DM().convert_to(s.QQ.poly_ring(parameter)).det()
    assert s.expand(actual.as_expr()-certificate['determinant'])==0
    n=len(powers)
    matrix=s.Matrix(4,frame.rows,lambda i,j:sum(frame[j,n*i+k]
        *s.prod(variables[u] for u in indices) for k,indices in enumerate(powers)))
    return {'data':data,'parameter':parameter,'excluded':excluded,
            'operator':operator,'denominator':denominator,
            'frame':frame,'matrix':matrix,
            'certificate':certificate}


def simplified_linear_relations(linear):
    """Four columns giving a direct rank-one-locus proof."""
    data=linear['data'];kind=data['kind'];L=linear['matrix']
    a,b,c,d,e=data['variables'];T=data['tau'];l=data['parameter'];n=data['constants'][0]
    change=s.eye(4);change[2,1]=2 if kind=='node' else 1;change[2,3]=1
    if kind=='node':
        new=L[:,1]*(-1)
        M=new.row_join(-L[:,3]/l**2).row_join(L[:,2]).row_join(L[:,0])
        R3=s.Matrix([0,-l**2*b,(l-1)*d,l*((-l**2+l+1)*b+d)])
        R4=s.Matrix([-l**2*b+l*(l+1)*c-l**3*d,l**3*(a+l*e),
                     (l-1)*(l**3*c-(l+1)*(l**4-l**2-1)*e),
                     a*(l**4-l**3-l**2-1)])
    else:
        M=L[:,0].row_join((L[:,2]-L[:,3])/4).row_join(L[:,1]).row_join(L[:,2])
        R3=s.Matrix([0,4*T**2*b,(T-1)*d,(T+1)*((3*T+1)*b-d)])
        R4=s.Matrix([-4*T**3*c+(1-9*T**2)*b+2*T*d,-4*T**3*(T*a+e),
                     (T-1)*(c-4*T*(T+1)*e),-4*T**3*(3*T+1)*a+(T-1)*c])
    R1=s.Matrix([d,0,0,-c]);R2=s.Matrix([b,0,(T-1)*e,n*a-e])
    expected=R1.row_join(R2).row_join(R3).row_join(R4)
    assert (change*M-expected).applyfunc(s.cancel).is_zero_matrix
    # The constant old-generator change and column operations are invertible
    # over the whole specified chart.  The following two residual minors
    # explain the exceptional parameters after e=1,b=c=d=0.
    if kind=='node':
        q={a:-l,b:0,c:0,d:0,e:1}
        expected_minor=-(l-1)**2*(l+1)**2*(l**2+1)
    else:
        q={a:-1/T,b:0,c:0,d:0,e:1}
        expected_minor=4*T*(T-1)**2*(2*T+1)
    residual=expected.subs(q).extract((2,3),(1,3)).det()
    assert s.cancel(residual-expected_minor)==0
    return expected


def minors(matrix,size):
    values=set()
    for rows in combinations(range(matrix.rows),size):
        for columns in combinations(range(matrix.cols),size):
            value=s.factor(matrix.extract(rows,columns).det())
            if value:
                values.add(s.fraction(value)[0])
    return sorted(values,key=s.default_sort_key)


def same_ideal(basis,expected,variables):
    other=s.groebner(expected,*variables,order='grevlex')
    assert all(other.reduce(q)[1]==0 for q in basis)
    assert all(basis.reduce(q)[1]==0 for q in other)


def verify_source_fibre_bound(kind):
    linear=relations(kind,1);quadratic=relations(kind,2)
    data=linear['data']; parameter=linear['parameter'];excluded=linear['excluded']
    L,N=linear['matrix'],quadratic['matrix']
    simplified_linear_relations(linear)
    a,b,c,d,e=data['variables']; tau=data['tau']; n=data['constants'][0]
    z=s.symbols('localizer')
    # These two visibly independent source identities make the affine chart
    # split exhaustive: rank<=1 forces (tau-1)*ce=(tau-1)*de=0.
    simple=s.Matrix([[d,b],[0,0],[c,-n*a+tau*e],[-c,n*a-e]])
    substitution=dict(zip(data['variables'],data['adapted_inputs']))
    identity=s.Matrix([data['old_kernel']])*simple.subs(substitution,simultaneous=True)
    assert all(s.factor(q)==0 for q in identity)
    assert s.expand(simple.extract((2,3),(0,1)).det()-(tau-1)*c*e)==0
    assert s.expand(simple.extract((0,2),(0,1)).det()
                   +simple.extract((0,3),(0,1)).det()-(tau-1)*d*e)==0
    charts=[('e_nonzero',{e:1,c:0,d:0},[a,b]),
            ('e_zero_c_nonzero',{e:0,c:1},[a,b,d]),
            ('e_c_zero_d_nonzero',{e:0,c:0,d:1},[a,b]),
            ('e_c_d_zero_a_nonzero',{e:0,c:0,d:0,a:1},[b]),
            ('only_b_nonzero',{e:0,c:0,d:0,a:0,b:1},[])]
    chart_certificates=[]
    for name,substitution,remaining in charts:
        variables=(z,*remaining,parameter)
        basis=s.groebner(minors(L.subs(substitution),2)+[z*excluded-1],
                         *variables,order='grevlex')
        if name=='e_nonzero':
            expected=([parameter**2+1,2*z-parameter,a+parameter,b]
                      if kind=='node' else [2*parameter+1,3*z-4,a-2,b])
        else:
            expected=[s.Integer(1)]
        same_ideal(basis,expected,variables)
        chart_certificates.append({'chart':name,'rank_one_ideal':list(map(str,basis))})
    value=s.I if kind=='node' else -s.Rational(1,2)
    point=(-s.I,0,0,0,1) if kind=='node' else (2,0,0,0,1)
    field=s.QQ.algebraic_field(s.I) if kind=='node' else s.QQ
    block=L.row_join(N).subs(parameter,value).applyfunc(s.expand)
    evaluate=block.subs(dict(zip(data['variables'],point))).to_DM().convert_to(field)
    assert evaluate.rank()==2
    # Zero-based full-block columns; node uses one linear and one quadratic
    # relation, cusp two quadratic relations.  Both exact witnesses equal -2.
    columns=(3,5) if kind=='node' else (6,22)
    rows=(1,2)
    if kind=='node':
        explicit=s.Matrix([b,0,a-e,-a-e]).row_join(s.Matrix([
            4*a*b-a*c+s.I*a*d+s.I*c*e,(1-s.I)*a**2,
            (1-s.I)*a*(a+(-1+s.I)*c-4*e),(-3+3*s.I)*a**2]))
    else:
        explicit=s.Matrix([-(9*a*b-3*a*c+4*a*d-2*c*e)/8,-a**2/4,
            3*a*(5*a-18*e)/32,-a*(7*a+48*c)/32]).row_join(s.Matrix([
            -a*b,0,a*(a+2*e)/4,-a*(a-4*e)/4]))
    assert (block[:,columns]-explicit).applyfunc(s.expand).is_zero_matrix
    witness=evaluate.extract(rows,columns).det()
    assert field.to_sympy(witness)==-2
    # Since every coefficient is rational in the parameter, conjugation
    # proves the lambda=-i case from lambda=i without a numerical test.
    return {'kind':kind,
            'parameter':str(parameter),'excluded_factor':str(excluded),
            'linear_rank_minor':str(s.factor(linear['certificate']['determinant'])),
            'quadratic_rank_minor':str(s.factor(quadratic['certificate']['determinant'])),
            'denominators_units_on_parameter_chart':'PASS',
            'simplified_linear_relations_and_exceptional_minors':'PASS',
            'all_original_relation_identities':'PASS',
            'full_frames_for_all_allowed_parameters':'PASS',
            'rank_one_linear_charts':chart_certificates,
            'exceptional_parameter':str(value),'exceptional_point':list(map(str,point)),
            'exceptional_block_rank':2,
            'exceptional_minor':{'rows':list(rows),'columns':list(columns),'value':'-2'},
            'conclusion':'At every geometric source point the generated sheaf has fibre dimension at most two.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--kind',choices=['node','cusp','all'],default='all')
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    kinds=['node','cusp'] if args.kind=='all' else [args.kind]
    result={'date':'2026-12-03','version':1,
            'results':[verify_source_fibre_bound(kind) for kind in kinds]}
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    print('PASS: moving-tau uniform relations and source fibre bound two.')

if __name__=='__main__':main()
