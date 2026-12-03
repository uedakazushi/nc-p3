#!/usr/bin/env python3
"""A characteristic-zero counterexample to a blanket quartic jet-rank<=4.

The exact QQ kernel of the original quartic substitution operator is rebuilt
and all seven identities are checked BEFORE any reduction modulo a prime.
The good-prime nonzero 5-by-5 Jacobian minor therefore proves rank five in
characteristic zero. No modular kernel is lifted or assumed to lift.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_node_finite_nonscalar as source


def verify():
    substitution={source.r:2,source.tau:3,source.u:4,
                  source.w:-s.Rational(137,15),source.m:6,source.n:-567}
    X=s.Integer(5)
    assert substitution[source.w]==-X-substitution[source.u]-s.Rational(2,3)/X
    assert substitution[source.n]==6*3*(4+X)-9*(4+X)**2
    data=source.model()
    data['inputs']=[s.factor(g.subs(substitution)) for g in data['inputs']]
    data['old_kernel']=[s.factor(g.subs(substitution)) for g in data['old_kernel']]
    data['parameters']=();data['unit_factors']=()
    matrix,powers,denominator,_=source.relation_operator(data,4,with_kernel=False)
    assert matrix.shape==(97,70)
    original=matrix.to_DM().convert_to(s.QQ)
    frame=original.nullspace().to_Matrix()
    assert frame.shape==(7,70)
    assert (original*frame.T.to_DM().convert_to(s.QQ)).is_zero_matrix
    point=(1,2,3,4,5)
    exponents=[tuple(indices.count(i) for i in range(5)) for indices in powers]
    jacobian=s.zeros(7,5)
    for i in range(7):
        for j in range(5):
            jacobian[i,j]=sum(frame[i,k]*exponent[j]*s.prod(
                s.Integer(point[h])**(exponent[h]-(h==j)) for h in range(5))
                for k,exponent in enumerate(exponents) if exponent[j])
    prime=1000003
    assert all(s.denom(x)%prime for x in frame)
    assert all(s.denom(x)%prime for x in jacobian)
    modular=jacobian.applyfunc(lambda x:int(s.numer(x))*
                    pow(int(s.denom(x)),-1,prime)%prime).to_DM().convert_to(s.GF(prime))
    _,row_pivots=modular.transpose().rref()
    selected=list(row_pivots)
    assert len(selected)==5
    determinant=int(modular.extract(selected,list(range(5))).det())
    assert determinant%prime
    return dict(parameters={str(k):str(v) for k,v in substitution.items()},
       line_parameter=str(X),original_operator_shape=[97,70],
       exact_QQ_quartic_dimension=7,all_seven_QQ_original_identities_verified=True,
       centre=list(point),good_prime=prime,selected_quartic_rows=selected,
       jacobian_minor_mod_prime=determinant,characteristic_zero_jet_rank=5,
       reduction_used_only_after_exact_QQ_kernel=True,
       assertion_refuted='every seven-quartic line-stratum system has jet rank at most four')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    print('PASS: exact QQ kernel has seven quartics; all identities hold;',
          'good-prime 5x5 jet minor',result['jacobian_minor_mod_prime'],'is nonzero.',flush=True)
    if args.json:
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
