#!/usr/bin/env python3
"""Exact whole-family opposite symmetries for an external AS top tensor.

JSON: tensor (256 coefficients), parameters, opposite_diagonal (four
nonzero constants), nakayama_exponents (four integers). Optional pre_basis
is a constant common basis change. Optional slot_bases supplies four
matrices regular and invertible on the declared localization. Optional klein_cocycle applies the
standard nontrivial Klein cocycle and verifies total character1 and color
ranks2211 or1122. unit_polynomials specifies the open parameter domain.
Optional relations supplies six quadratic rows and certifies the full480
highest intersection line before any basis change. If relation_membership_only
is true, check all480 equations without recomputing kernel dimension; the
one-dimensional top then remains an explicit source-AS hypothesis. Default coefficient
field Q(a), a primitive eighth root. Source AS over its stated whole domain
is an external hypothesis. Polynomial identities include special values;
generic ranks do not certify AS or special-fiber ranks. No source table is
stored here. A constant nonzero coefficient certifies a nonzero tensor at
every parameter value, including the values omitted from the source AS set.
"""
import argparse
import json
from functools import cache
from itertools import product
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def certificate(data):
    x=sp.Symbol('_cyclotomic_variable')
    order=data.get('cyclotomic_order',8)
    root=sp.CRootOf(sp.cyclotomic_poly(order,x),0)
    base=sp.QQ.algebraic_field(root)
    parameters=[sp.Symbol(p) for p in data.get('parameters',[])]
    field=base.frac_field(*parameters) if parameters else base
    root_symbol=sp.Symbol(data.get('root_symbol','a'))
    names={str(root_symbol):root_symbol,**{str(p):p for p in parameters}}
    generator=field.convert(base.unit,base)
    @cache
    def parse(v):
        expr=sp.sympify(v,locals=names)
        assert not expr.has(sp.Float)
        numerator,denominator=sp.fraction(sp.cancel(expr))
        def evaluate(part):
            answer=field.zero
            for c in sp.Poly(part,root_symbol).all_coeffs():
                answer=answer*generator+field.from_sympy(c)
            return answer
        return evaluate(numerator)/evaluate(denominator)
    def constant(v):
        if not parameters:return True
        return (len(v.numer.terms())<=1 and
                all(all(n==0 for n in m) for m,c in v.numer.terms()) and
                all(all(n==0 for n in m) for m,c in v.denom.terms()))
    units=[parse(v) for v in data.get('unit_polynomials',[])]
    assert all(v and (not parameters or v.denom.is_ground) for v in units)
    def localized_unit(poly):
        if not poly:return False
        for v in units:
            while True:
                common=poly.gcd(v.numer)
                if common.is_ground:break
                poly=poly.exquo(common)
        return poly.is_ground
    words=list(product(range(4),repeat=4));index={q:j for j,q in enumerate(words)}
    w=list(map(parse,data['tensor']));assert len(w)==256
    recovered=False
    membership=False
    if 'relations' in data:
        R=DomainMatrix([list(map(parse,row))for row in data['relations']],(6,16),field)
        assert R.rank()==6
        ann=R.nullspace().transpose().to_list()
        equations=[]
        for pos in range(3):
            rest=[j for j in range(4)if j not in (pos,pos+1)]
            for outside in product(range(4),repeat=2):
                for j in range(10):
                    equations.append([ann[4*q[pos]+q[pos+1]][j]
                        if tuple(q[k]for k in rest)==outside else field.zero for q in words])
        E=DomainMatrix(equations,(480,256),field)
        assert (E*DomainMatrix([[v]for v in w],(256,1),field)).is_zero_matrix
        membership=True
        if not data.get('relation_membership_only',False):
            assert E.rank()==255
            recovered=True
    if parameters:
        assert all(localized_unit(v.denom)for v in w)
    assert any(v and constant(v) for v in w)
    d=list(map(parse,data['opposite_diagonal']))
    assert len(d)==4 and all(v and constant(v)for v in d)
    nu=[parse(data.get('root_symbol','a')+'**'+str(n))for n in data['nakayama_exponents']]
    assert len(nu)==4
    assert all(not(w[index[q[-1:]+q[:-1]]]+nu[q[-1]]*v)for q,v in zip(words,w))
    if 'pre_basis' in data:
        B=[list(map(parse,row)) for row in data['pre_basis']]
        assert len(B)==4 and all(len(row)==4 for row in B)
        assert all(constant(v) for row in B for v in row)
        assert DomainMatrix(B,(4,4),field).det()
        for slot in range(4):
            w=[sum((B[q[slot]][a]*w[index[q[:slot]+(a,)+q[slot+1:]]]
                    for a in range(4)),field.zero)for q in words]
    if 'slot_bases' in data:
        assert len(data['slot_bases'])==4
        for slot,rows in enumerate(data['slot_bases']):
            B=[list(map(parse,row))for row in rows]
            assert len(B)==4 and all(len(row)==4 for row in B)
            det=DomainMatrix(B,(4,4),field).det()
            assert det
            if parameters:
                assert all(localized_unit(v.denom)for row in B for v in row)
                assert localized_unit(det.numer) and localized_unit(det.denom)
            w=[sum((B[q[slot]][a]*w[index[q[:slot]+(a,)+q[slot+1:]]]
                    for a in range(4)),field.zero)for q in words]
    colors=None
    if data.get('klein_cocycle'):
        assert all(not v or q[0]^q[1]^q[2]^q[3]==1 for q,v in zip(words,w))
        w=[v*(-1)**sum((q[a]>>1)*(q[b]&1)for a in range(4)
                      for b in range(a+1,4))for q,v in zip(words,w)]
    moved=[v*d[q[2]]*d[q[3]]for q,v in zip(words,w)]
    for q,v in zip(words,moved):
        assert not(v-moved[index[q[2],q[1],q[0],q[3]]]),('opposite02',q)
        assert not(v-moved[index[q[0],q[3],q[2],q[1]]]),('opposite13',q)
    def rank(ordering):
        values=[moved[index[tuple(q[ordering.index(j)]for j in range(4))]]for q in words]
        matrix=DomainMatrix([values[j:j+16]for j in range(0,256,16)],(16,16),field)
        return matrix.rank()
    ranks=[rank(o)for o in [(0,1,2,3),(1,2,3,0),(0,2,1,3)]]
    assert ranks[:2]==[6,6] and 0<ranks[2]<=8,ranks
    if data.get('klein_cocycle'):
        colors=[DomainMatrix([[moved[index[a,a^h,c,c^h^1]]for c in range(4)]
                              for a in range(4)],(4,4),field).rank()for h in range(4)]
        assert colors in ([2,2,1,1],[1,1,2,2])
    return {'field':str(field),'polynomial_family':not units,'constant_nonzero_top_coefficient':True,
            'supplied_relations_full_480_top_line_checked':recovered,
            'supplied_relations_all_480_membership_checked':membership,
            'inverted_parameter_polynomials':data.get('unit_polynomials',[]),
            'common_constant_pre_basis':'pre_basis' in data,
            'regular_invertible_four_position_bases':'slot_bases' in data,
            'klein_cocycle':bool(data.get('klein_cocycle')),'generic_color_ranks':colors,
            'invertible_constant_changes_at_positions':[2,3],
            'all_256_coefficients_fixed_by_both_opposite_swaps':True,
            'generic_adjacent_and_opposite_ranks':ranks,
            'all_parameter_values_and_cyclotomic_conjugates':True,
            'scope':'Exact whole-family identity, including optional Klein cocycle and base changes. All-degree AS and special-fiber ranks remain separate source inputs. Component membership uses the stated bisymmetric closure theorem, or the Klein color-locus irreducibility theorem when the cocycle option is used.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(Path(args.input).read_text()))},indent=2))
