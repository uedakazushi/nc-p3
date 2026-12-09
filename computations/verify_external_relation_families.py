#!/usr/bin/env python3
"""Exact certificates for supplied alternating shifts and relation families.

Input rows are six 16-entry relation vectors over Q(i,sqrt(2)). No external
coefficient tables are stored. A `parameters` list selects the family mode;
`point` supplies its exact base point. Otherwise `first` and `second` are
invertible 4x4 matrices. Optional `target_relations` and `target_basis`
verify a graded coordinate comparison after descent. `cyclic_diagonal`
certifies the new top tensor's twisted rotation. All-degree AS is an
external hypothesis and is never inferred from these finite calculations.
Optional `contraction_weights` checks that simultaneous diagonal scaling
of the generators has the constant commutator six-plane as its limit.
`--contraction-only` performs only this check. Optional `unit_polynomials`
also certifies that every coefficient is defined on the stated localization.
Optional `quantum_ratios` replaces the commutator limit by six nonzero
constant quantum ratios in pair order01,02,03,12,13,23. The complete six-plane
is compared and all four triangle ratios are returned.
In family mode, `modular_prime` additionally checks linear tensor ranks
when the normalized top at the base point has rational coefficients.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp
from verify_external_relation_deformations import K, mat, mk, null, piv, sub, cols, words, ix


def exact_matrix(rows, parameters=()):
    result=sp.Matrix([[sp.sympify(v) for v in row] for row in rows])
    assert all(not v.has(sp.Float) for v in result)
    domain=K.frac_field(*parameters) if parameters else K
    for v in result:domain.from_sympy(v)
    return result


def top_equations(annihilator):
    rows=[]
    for position in range(3):
        for column in range(10):
            for outside in product(range(4),repeat=2):
                row=[0]*256
                for a,b in product(range(4),repeat=2):
                    word=((a,b)+outside if position==0 else
                          (outside[0],a,b,outside[1]) if position==1 else outside+(a,b))
                    row[ix[word]]=annihilator[4*a+b,column]
                rows.append(row)
    return mat(rows)


def orbit_matrix(top):
    tensor=[r[0] for r in top.to_list()]
    return mk([[tensor[ix[q[:slot]+(b,)+q[slot+1:]]] if q[slot]==a else K.zero
                for slot,a,b in product(range(4),repeat=3)] for q in words])


def same_rows(first,second):
    a,b=mat(first.tolist()),mat(second.tolist())
    assert len(piv(a))==len(piv(b))==len(piv(a.vstack(b)))==6


def polynomial_contraction(data):
    parameters=[sp.Symbol(v) for v in data.get('parameters',[])]
    relations=exact_matrix(data['relations'],parameters)
    assert relations.shape==(6,16)
    if 'unit_polynomials' in data and parameters:
        units=[sp.Poly(sp.sympify(v),*parameters,domain=K)
               for v in data['unit_polynomials']]
        assert all(not v.is_zero for v in units)
        for value in relations:
            denominator=sp.Poly(sp.denom(sp.cancel(value)),*parameters,domain=K)
            for unit in units:
                while True:
                    common=denominator.gcd(unit)
                    if common.total_degree()==0:break
                    denominator=denominator.exquo(common)
            assert denominator.total_degree()==0
    weights=data['contraction_weights']
    assert len(weights)==4 and all(isinstance(n,int) for n in weights)
    pair_weights=[weights[a]+weights[b] for a,b in product(range(4),repeat=2)]
    initial=sp.zeros(6,16);orders=[];excess=set()
    for j in range(6):
        support=[h for h in range(16) if sp.cancel(relations[j,h])!=0]
        assert support
        order=min(pair_weights[h] for h in support);orders.append(order)
        for h in support:
            excess.add(pair_weights[h]-order)
            if pair_weights[h]==order:initial[j,h]=sp.cancel(relations[j,h])
    # A fixed full-rank limit proves the statement at every parameter where
    # the supplied coefficients are defined, including all their zero loci.
    assert all(not value.free_symbols for value in initial)
    ratios=[sp.sympify(v)for v in data.get('quantum_ratios',['1']*6)]
    assert len(ratios)==6 and all(v!=0 and not v.free_symbols and not v.has(sp.Float)for v in ratios)
    for v in ratios:K.from_sympy(v)
    commutators=sp.zeros(6,16);row=0;pair_ratios={}
    for a in range(4):
        for b in range(a+1,4):
            pair_ratios[a,b]=ratios[row]
            commutators[row,4*a+b]=1;commutators[row,4*b+a]=-ratios[row];row+=1
    same_rows(initial,commutators)
    faces=[sp.simplify(pair_ratios[a,b]*pair_ratios[b,c]/pair_ratios[a,c])
           for a in range(4)for b in range(a+1,4)for c in range(b+1,4)]
    if 'expected_triangle_ratios' in data:
        expected=[sp.sympify(v)for v in data['expected_triangle_ratios']]
        assert len(expected)==4 and all(sp.simplify(a-b)==0 for a,b in zip(faces,expected))
    return {'weights':weights,'row_orders':orders,
            'nonnegative_weight_excesses':sorted(excess),
            'inverted_parameter_polynomials':data.get('unit_polynomials','not specified'),
            'constant_limit':'the quantum six-plane' if 'quantum_ratios' in data else 'the commutator six-plane',
            'quantum_ratios':list(map(str,ratios)),
            'triangle_ratios':list(map(str,faces)),
            'scope':'All parameters where input coefficients are defined; all-degree AS/flatness supplied separately.'}


def alternating(data):
    relations=exact_matrix(data['relations']);assert relations.shape==(6,16)
    u=exact_matrix(data['first']);v=exact_matrix(data['second'])
    assert u.shape==v.shape==(4,4) and u.det()!=0 and v.det()!=0
    for a,b in [(u,v),(v,u)]:
        same_rows(relations,relations*sp.kronecker_product(a,b).T)
    shifted=relations*sp.kronecker_product(sp.eye(4),u.inv()).T
    source=mat(relations.tolist())
    ordinary_rank=len(piv(source.vstack(mat((relations*sp.kronecker_product(u,u).T).tolist()))))
    if 'target_relations' in data:
        target=exact_matrix(data['target_relations']);basis=exact_matrix(data['target_basis'])
        assert basis.shape==(4,4) and basis.det()!=0
        same_rows(shifted,target*sp.kronecker_product(basis,basis).T)
    annihilator=null(mat(shifted.tolist()));assert annihilator.shape==(16,10)
    equations=top_equations(annihilator.to_Matrix());top=null(equations)
    assert top.shape==(256,1)
    tensor=[r[0] for r in top.to_list()]
    diagonal=[K.from_sympy(sp.sympify(v)) for v in data['cyclic_diagonal']]
    assert len(diagonal)==4
    assert all(tensor[ix[q[1:]+q[:1]]]==diagonal[q[0]]*tensor[ix[q]] for q in words)
    first_cut=mk([[tensor[ix[(a,)+q]] for q in product(range(4),repeat=3)]for a in range(4)])
    assert len(piv(first_cut))==4
    return {'mode':'alternating_shift','crossed_row_spaces':'equal in both orders',
            'ordinary_first_map_union_rank':ordinary_rank,'top_kernel_dimension':1,
            'twisted_rotation_diagonal':data['cyclic_diagonal'],
            'graded_target_comparison':'verified' if 'target_relations' in data else 'not supplied'}


def family_tangent(data):
    parameters=[sp.Symbol(v) for v in data['parameters']]
    point={t:sp.sympify(data['point'][str(t)]) for t in parameters}
    relations=exact_matrix(data['relations'],parameters);assert relations.shape==(6,16)
    base=mat(relations.subs(point).tolist());columns=piv(base);assert len(columns)==6
    others=[j for j in range(16) if j not in columns]
    block=relations[:,columns];determinant=sp.factor(block.det())
    assert determinant.subs(point)!=0
    annihilator=sp.zeros(16,10);sol=-block.inv()*relations[:,others]
    for k,j in enumerate(others):annihilator[j,k]=1
    for i,j in enumerate(columns):annihilator[j,:]=sol[i,:]
    assert (relations*annihilator).applyfunc(sp.cancel)==sp.zeros(6,10)
    equations=top_equations(annihilator.subs(point));top=null(equations)
    assert top.shape==(256,1)
    pivot_columns=piv(equations)
    pivot_rows=piv(cols(equations,pivot_columns).transpose())
    inverse=sub(equations,pivot_rows,pivot_columns).inv();derivatives=[]
    for t in parameters:
        right=-top_equations(annihilator.diff(t).subs(point))*top
        solution=inverse*sub(right,pivot_rows,[0]);values=solution.to_list()
        derivative=[[K.zero] for _ in range(256)]
        for j,k in enumerate(pivot_columns):derivative[k][0]=values[j][0]
        derivative=mk(derivative)
        assert (equations*derivative-right).is_zero_matrix
        derivatives.append(derivative)
    orbit=orbit_matrix(top)
    result={'mode':'family_tangent','relation_pivot_columns':columns,
            'relation_pivot_determinant':str(determinant),'top_kernel_dimension':1,
            'affine_orbit_dimension':len(piv(orbit)),
            'affine_orbit_plus_parameter_differential_rank':len(piv(orbit.hstack(*derivatives))),
            'parameter_count':len(parameters)}
    if 'modular_prime' in data:
        from verify_external_finite_window import linear_certificate
        prime=data['modular_prime'];assert sp.isprime(prime) and prime>3
        rational=[sp.cancel(K.to_sympy(row[0])) for row in top.to_list()]
        assert all(value.is_Rational for value in rational)
        residues=[int(sp.numer(value))*pow(int(sp.denom(value)),-1,prime)%prime
                  for value in rational]
        result['modular_linear_ranks']=linear_certificate({'prime':prime,'tensor':residues})
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    parser.add_argument('--contraction-only',action='store_true')
    args=parser.parse_args();data=json.loads(Path(args.input).read_text())
    result=({'mode':'contraction_only'} if args.contraction_only else
            family_tangent(data) if 'parameters' in data else alternating(data))
    if args.contraction_only:assert 'contraction_weights' in data
    if 'contraction_weights' in data:
        result['polynomial_contraction']=polynomial_contraction(data)
    print(json.dumps({'status':'PASS','coefficient_field':'Q(i,sqrt(2))',**result},indent=2))
