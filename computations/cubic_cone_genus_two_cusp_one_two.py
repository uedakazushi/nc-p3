#!/usr/bin/env python3
"""Original H5 for cuspidal j=1,d=2,n=4, surviving chain lengths (3,1).

2026-12-03 / v1.  The (2,2) configuration is excluded separately by the
actual-conductor divisor.  This constructor starts from the original
twelve F2 coefficients, keeps the full terminal first-jet endomorphism,
and uses q0=[rho:1].  In particular rho=0 is the smooth infinite mother,
not a denominator-zero specialization of a finite-mother formula.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp
from cubic_cone_genus_two_attached_general import relation_operator, unit_on_chart

t,U,V,s=sp.symbols('t U V s')
rho,gamma,lam=sp.symbols('rho gamma lam')
j11,j12,j21,j22=sp.symbols('j11 j12 j21 j22')
eta_A,eta_B=sp.symbols('eta_A eta_B')
Y=sp.symbols('a b c d e')


def zero(value):
    if isinstance(value,sp.MatrixBase):
        assert all(sp.cancel(x)==0 for x in value)
    else:
        assert sp.cancel(value)==0,sp.factor(value)


def coefficients(f):
    p=sp.Poly(f,t,U,V)
    return sp.Matrix([p.coeff_monomial(t**i*U**2) for i in range(2)]
        +[p.coeff_monomial(t**i*U*V) for i in range(4)]
        +[p.coeff_monomial(t**i*V**2) for i in range(6)])


def q0_evaluate(f):
    """Binary quadratic coefficients in the global frame at [s:t]=[rho:1]."""
    coeff=coefficients(f)
    return sp.Matrix([sum(coeff[i]*rho**(1-i) for i in range(2)),
        sum(coeff[2+i]*rho**(3-i) for i in range(4)),
        sum(coeff[6+i]*rho**(5-i) for i in range(6))])


def homogeneous_coefficients(f):
    coeff=coefficients(f)
    return (sum(coeff[i]*s**(1-i)*t**i for i in range(2)),
        sum(coeff[2+i]*s**(3-i)*t**i for i in range(4)),
        sum(coeff[6+i]*s**(5-i)*t**i for i in range(6)))


def model(pencil='constant',verify=True):
    """Return the complete H5 with arbitrary terminal 2x2 endomorphism.

    constant: eta=(eta_A,eta_B,1), eta_B^2-eta_A != 0.
    mixed:    eta=(eta_A,1,0), automatically base-point-free.
    rho,gamma,lambda and all four joint entries are arbitrary.
    """
    if pencil not in ('constant','mixed'):
        raise ValueError(pencil)
    raw=sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3 C4 C5')
    A0,A1,B0,B1,B2,B3,C0,C1,C2,C3,C4,C5=raw
    raw_input=(A0+A1*t)*U**2+sum(raw[2+i]*t**i for i in range(4))*U*V \
        +sum(raw[6+i]*t**i for i in range(6))*V**2
    terminal=sp.Matrix([B0,C3+gamma*B1])
    first_jet=sp.Matrix([B1,C4+gamma*B2+gamma**2*A0])
    joint=sp.Matrix([[j11,j12],[j21,j22]])
    eta=sp.Matrix([[eta_A,eta_B,1]]) if pencil=='constant' else sp.Matrix([[eta_A,1,0]])
    discriminant=sp.factor(eta[1]**2-eta[0]*eta[2])
    conditions=sp.Matrix([C0,C1,C2+gamma*B0,A0+lam*B0]
        +list(first_jet-joint*terminal)+[(eta*q0_evaluate(raw_input))[0]])
    constraints=conditions.jacobian(raw)
    six=[
        -lam*U**2+(1+j11*t)*U*V
            +(-gamma*t**2-gamma*j11*t**3+(j21+gamma**2*lam)*t**4)*V**2,
        j12*t*U*V+((1-gamma*j12)*t**3+j22*t**4)*V**2,
        t*U**2,
        t**2*U*V-gamma*t**4*V**2,
        t**3*U*V,
        t**5*V**2,
    ]
    eliminate=5 if pencil=='constant' else 4
    functional=lambda f:sp.cancel((eta*q0_evaluate(f))[0])
    pivot=functional(six[eliminate])
    inputs=[sp.expand(f-functional(f)*six[eliminate])
        for i,f in enumerate(six) if i!=eliminate]
    frame=sp.Matrix.hstack(*[coefficients(f) for f in inputs])

    # Use the unimodular coefficient coordinate C3_new=C3+gamma*B1.
    # A fixed original coefficient minor need not be a unit; the change is
    # explicit and has determinant one on every specialization.
    coefficient_change=sp.eye(12)
    coefficient_change[9,3]=gamma
    transformed_constraints=constraints*coefficient_change.inv()
    transformed_frame=coefficient_change*frame
    free_rows=[2,9,1,4,5] if pencil=='constant' else [2,9,1,4,11]
    pivot_columns=[i for i in range(12) if i not in free_rows]
    constraint_minor=sp.factor(transformed_constraints[:,pivot_columns].det())
    frame_minor=sp.factor(transformed_frame[free_rows,:].det())
    old_kernel=[(1-rho*t)*U,V,t**2*V,t**3*V]
    parameters=tuple(sorted(set().union(*(f.free_symbols for f in inputs),
                                      *(f.free_symbols for f in old_kernel))-{t,U,V},
                            key=sp.default_sort_key))
    units=(discriminant,) if pencil=='constant' else ()

    if verify:
        zero(coefficient_change.det()-1)
        zero(pivot-1);zero(frame_minor-1)
        assert constraint_minor in (sp.Integer(1),sp.Integer(-1))
        zero(constraints*frame)
        six_frame=sp.Matrix.hstack(*[coefficients(f) for f in six])
        zero(constraints[:6,:]*six_frame)
        zero((coefficient_change*six_frame)[[2,9,1,4,5,11],:]-sp.eye(6))
        zero(sp.Matrix.hstack(*[q0_evaluate(six[i]) for i in (2,4,5)])-sp.eye(3))
        z,x,y,old_u=sp.symbols('z x y U_old')
        for f in inputs:
            coeff=coefficients(f);replacement=dict(zip(raw,coeff))
            weak=sp.cancel(f.subs({U:gamma*t**2+t**3*z,V:1},simultaneous=True)/t**3)
            assert sp.denom(weak)==1
            constant=sp.Poly(weak,t).coeff_monomial(1)
            linear=sp.Poly(weak,t).coeff_monomial(t)
            J0=terminal.subs(replacement,simultaneous=True)
            J1=first_jet.subs(replacement,simultaneous=True)
            zero(constant-J0[0]*z-J0[1])
            zero(linear-J1[0]*z-J1[1]);zero(J1-joint*J0)
            zero(f.subs({t:0,U:1,V:lam},simultaneous=True))
            zero(functional(f))
            # Undo the elementary transformation globally.  The t=1
            # chart contains q0 for every rho, including rho=0.
            ah,bh,ch=homogeneous_coefficients(f)
            ell=s-rho*t
            original=sp.expand(ah*old_u**2+ell*bh*old_u*V+ell**2*ch*V**2)
            local=sp.expand(original.subs({s:rho+x,t:1,old_u:y,V:1},simultaneous=True))
            local_poly=sp.Poly(local,x,y)
            assert all(sum(mon)>=2 for mon in local_poly.monoms())
            initial=sum(coefficient*x**mon[0]*y**mon[1]
                for mon,coefficient in local_poly.terms() if sum(mon)==2)
            q0=q0_evaluate(f)
            zero(initial-q0[0]*y**2-q0[1]*x*y-q0[2]*x**2)
        # The complete H5 has both terminal coefficients and the two
        # proper-b first jets independently, without parameter inversions.
        terminal_matrix=sp.Matrix.hstack(*[terminal.subs(dict(zip(raw,coefficients(f))),
            simultaneous=True) for f in inputs])
        zero(terminal_matrix[:,:2]-sp.eye(2))
        b_jet=sp.Matrix.hstack(*[sp.Matrix([coefficients(f)[2],
            coefficients(f)[1]+lam*coefficients(f)[3]]) for f in inputs])
        zero(b_jet[:,[0,2]].det()-1)

    return dict(kind='cusp_one_two',pattern='three_one',pencil=pencil,
        rho=rho,variables=Y,source_variables=(t,U,V),parameters=parameters,
        unit_factors=units,inputs=inputs,six_sections=six,old_kernel=old_kernel,
        raw_variables=raw,raw_input=raw_input,constraints=constraints,
        coefficient_frame=frame,coefficient_change=coefficient_change,
        transformed_constraints=transformed_constraints,
        constraint_columns=pivot_columns,constraint_minor=constraint_minor,
        free_coefficient_rows=free_rows,frame_minor=frame_minor,
        terminal_jet=terminal,first_terminal_jet=first_jet,joint_matrix=joint,
        quadratic_pencil_functional=eta,quadratic_pencil_discriminant=discriminant,
        pencil_pivot=pivot)


def reduced_model(verify=True):
    """Impose the separately proved trace=rho and centered mixed pencil.

    No matrix entry is inverted; rho=0 and gamma=0 remain in the chart.
    """
    data=model('mixed',verify=verify)
    substitution={eta_A:0,j22:rho-j11}
    for key in ('inputs','six_sections'):
        data[key]=[sp.expand(f.subs(substitution,simultaneous=True)) for f in data[key]]
    for key in ('constraints','coefficient_frame','transformed_constraints',
                'joint_matrix','quadratic_pencil_functional'):
        data[key]=data[key].subs(substitution,simultaneous=True).applyfunc(sp.expand)
    data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']),
        *(f.free_symbols for f in data['old_kernel']))-{t,U,V},key=sp.default_sort_key))
    data['unit_factors']=()
    data['parameter_substitution']=substitution
    data['residue_reduced']=True
    if verify:
        zero(sp.trace(data['joint_matrix'])-rho)
        zero(data['constraints']*data['coefficient_frame'])
        zero(data['transformed_constraints'][:,data['constraint_columns']].det()-data['constraint_minor'])
        zero((data['coefficient_change']*data['coefficient_frame'])[data['free_coefficient_rows'],:].det()-1)
        for f in data['inputs']:zero(q0_evaluate(f)[1])
    return data


def normalized_model(joint='nontriangular',verify=True):
    """Fibre-scale j12!=0 to one, or keep the entire j12=0 hyperplane.

    No diagonal or lower matrix entry is inverted.  All remaining
    parameters, including rho=0, are arbitrary affine parameters.
    """
    if joint not in ('nontriangular','triangular','general'):
        raise ValueError(joint)
    data=reduced_model(verify=verify)
    substitution={} if joint=='general' else {j12:1 if joint=='nontriangular' else 0}
    for key in ('inputs','six_sections'):
        data[key]=[sp.expand(f.subs(substitution)) for f in data[key]]
    for key in ('constraints','coefficient_frame','transformed_constraints',
                'joint_matrix','quadratic_pencil_functional'):
        data[key]=data[key].subs(substitution).applyfunc(sp.expand)
    data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']),
        *(f.free_symbols for f in data['old_kernel']))-{t,U,V},key=sp.default_sort_key))
    data['parameter_substitution']={**data['parameter_substitution'],**substitution}
    data['joint_chart']=joint
    if verify:
        zero(data['constraints']*data['coefficient_frame'])
        zero(data['transformed_constraints'][:,data['constraint_columns']].det()-data['constraint_minor'])
        zero((data['coefficient_change']*data['coefficient_frame'])[data['free_coefficient_rows'],:].det()-1)
    return data


def verify_fibre_scaling():
    data=reduced_model()
    scale=sp.symbols('scale',nonzero=True)
    change={gamma:gamma/scale,lam:scale*lam,j12:scale*j12,j21:j21/scale}
    target=data['constraints'].subs(change,simultaneous=True)
    P=sp.diag(scale,1)
    zero(data['joint_matrix'].subs(change,simultaneous=True)
         -P*data['joint_matrix']*P.inv())
    transformed=[]
    for f in data['inputs']:
        fnew=sp.expand(f.subs(U,scale*U))
        coeff=coefficients(fnew)
        zero(target*coeff)
        old_coeff=dict(zip(data['raw_variables'],coefficients(f)))
        new_coeff=dict(zip(data['raw_variables'],coeff))
        for key in ('terminal_jet','first_terminal_jet'):
            zero(data[key].subs(change,simultaneous=True).subs(new_coeff,simultaneous=True)
                -P*data[key].subs(old_coeff,simultaneous=True))
        transformed.append(fnew)
    zero(sp.Matrix([f.subs(U,scale*U) for f in data['old_kernel']])
        -sp.diag(scale,1,1,1)*sp.Matrix(data['old_kernel']))
    return dict(original_constraints_preserved=True,terminal_jet_conjugation_verified=True,
        parameter_map='gamma/scale, scale*lambda, scale*j12, j21/scale',
        nontriangular_normalization='scale=1/j12',rho_zero_retained=True)


def verify_all():
    result={}
    for pencil in ('constant','mixed'):
        data=model(pencil)
        result[pencil]=dict(dimension=5,base_conditions_rank=4,joint_conditions_rank=2,
            pencil_condition_rank=1,coefficient_change_determinant=1,
            transformed_constraint_minor=str(data['constraint_minor']),
            transformed_frame_minor=str(data['frame_minor']),
            q0_evaluation_minor=1,includes_infinite_mother_rho_zero=True,
            includes_negative_section_proper_point_lambda_zero=True,
            includes_zero_third_jet_gamma=True,
            original_constraints_and_terminal_jets_verified=True)
        print(pencil,'original H5, all terminal jets, q0 infinity included PASS',flush=True)
    data=reduced_model()
    result['reduced']=dict(parameters=list(map(str,data['parameters'])),
        dimension=5,trace='rho',centered_pencil=True,all_parameters_affine=True)
    print('trace-reduced centered H5 over all six affine parameters PASS',flush=True)
    result['fibre_scaling']=verify_fibre_scaling()
    for joint in ('nontriangular','triangular'):
        data=normalized_model(joint)
        result[joint]=dict(parameters=list(map(str,data['parameters'])),
            dimension=5,all_parameters_affine=True,original_constraints_verified=True)
    print('fibre scaling and both normalized joint charts PASS',flush=True)
    # Class identities underlying the (2,2) exclusion and (3,1) residual.
    fibre=sp.Matrix([1,-1,0,-1,0]);ea=sp.Matrix([0,1,-1,0,0])
    ea2=sp.Matrix([0,0,1,0,0]);eb2=sp.Matrix([0,0,0,0,1])
    zero(fibre+2*ea+ea2-eb2-sp.Matrix([1,1,-1,-1,-1]))
    fibre31=sp.Matrix([1,-1,0,0,-1]);ea23=sp.Matrix([0,0,1,-1,0])
    zero(fibre31+2*ea+ea23-sp.Matrix([1,1,-1,-1,-1]))
    degree=sp.Matrix([[2,1,1,1,1]])
    zero(degree*sp.Matrix.hstack(fibre,ea))
    zero(degree*sp.Matrix.hstack(ea2,eb2)-sp.ones(1,2))
    zero(degree*sp.Matrix.hstack(fibre31,ea,ea23))
    result['centre_classes']=dict(two_two_terminal_coefficients=[1,-1],
        two_two_terminal_input_degrees=[1,1],three_one_contracted_coefficients=[1,2,1])
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify_all()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
