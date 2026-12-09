#!/usr/bin/env python3
"""Exact point-chart and modular four-position certificates for supplied rows.

No external coefficient table is stored here. --input JSON supplies six
16-entry `relations` over Q(i,sqrt(2)), `prime`, `sqrt_minus_one`, `sqrt_two`,
and `point_chart` with `index` and polynomial `generators` in x0,...,x3.
The specified chart ideal is compared in both directions with the maximal
minors of the left evaluation matrix. All other charts on x_index=0 are
tested to have dimension at most zero.

Modular ranks give characteristic-zero tangent upper and orbit/opposite
rank lower bounds ONLY when the input is known to be standard Koszul AS4.
That hypothesis supplies the characteristic-zero top line and rank-six
cuts; it is not inferred from these finite calculations.
"""
import argparse
from itertools import combinations, product
import json
from pathlib import Path

from flint import nmod_mat
import sympy as sp

WORDS=list(product(range(4),repeat=4))
INDEX={w:n for n,w in enumerate(WORDS)}


def certificate(path):
    data=json.loads(Path(path).read_text())
    domain=sp.QQ.algebraic_field(sp.I,sp.sqrt(2))
    parse=lambda v:sp.sympify(v,locals={'I':sp.I})
    rows=sp.Matrix([[parse(v) for v in row] for row in data['relations']])
    assert rows.shape==(6,16)
    assert all(not v.free_symbols and not v.has(sp.Float) for v in rows)
    for v in rows:domain.from_sympy(v)
    x=sp.symbols('x0:4')
    evaluation=sp.Matrix(6,4,lambda n,b:sum(rows[n,4*a+b]*x[a] for a in range(4)))
    minors=[sp.expand(evaluation[list(indices),:].det(method='domain-ge'))
            for indices in combinations(range(6),4)]
    chart=data['point_chart'];t=chart['index'];assert t in range(4)
    variables=[x[j] for j in range(4) if j!=t]
    original=[f.subs(x[t],1) for f in minors]
    target=[parse(f) for f in chart['generators']]
    old_basis=sp.groebner(original,*variables,domain=domain)
    new_basis=sp.groebner(target,*variables,domain=domain)
    assert all(old_basis.reduce(f)[1]==0 for f in target)
    assert all(new_basis.reduce(f)[1]==0 for f in original)
    boundary=[]
    for j in range(4):
        if j==t:continue
        polynomials=[f.subs({x[t]:0,x[j]:1}) for f in minors]
        basis=sp.groebner(polynomials,*[x[k] for k in range(4) if k not in (t,j)],domain=domain)
        unit=any(poly.as_expr()==1 for poly in basis.polys)
        assert unit or basis.is_zero_dimensional
        boundary.append({'chart':j,'empty':unit,'dimension_at_most':0})
    prime=data['prime'];imag=data['sqrt_minus_one'];sqrt_two=data['sqrt_two']
    assert sp.isprime(prime) and prime>3
    assert (imag**2+1)%prime==0 and (sqrt_two**2-2)%prime==0
    def residue(value):
        value=sp.expand(value).subs({sp.I:imag,sp.sqrt(2):sqrt_two})
        value=sp.Rational(value)
        return int(value.p)*pow(int(value.q),-1,prime)%prime
    relation=nmod_mat([[residue(rows[j,k]) for k in range(16)] for j in range(6)],prime)
    annihilator,n=relation.nullspace();assert n==10
    equations=[]
    for position in range(3):
        for j in range(10):
            for outer in product(range(4),repeat=2):
                row=[0]*256
                for a,b in product(range(4),repeat=2):
                    word=((a,b)+outer if position==0 else
                          (outer[0],a,b,outer[1]) if position==1 else outer+(a,b))
                    row[INDEX[word]]=int(annihilator[4*a+b,j])
                equations.append(row)
    kernel,n=nmod_mat(equations,prime).nullspace();assert n==1
    tensor=[int(kernel[j,0]) for j in range(256)]
    tangent=[];cut_ranks=[]
    for order in [(0,1,2,3),(1,2,3,0)]:
        flat=nmod_mat(16,16,[tensor[INDEX[tuple(word[order.index(j)] for j in range(4))]]
                             for word in WORDS],prime)
        cut_ranks.append(flat.rank())
        left,l=flat.transpose().nullspace();right,r=flat.nullspace();assert l==r==10
        for j,k in product(range(10),repeat=2):
            tangent.append([int(left[4*w[order[0]]+w[order[1]],j]*
                                right[4*w[order[2]]+w[order[3]],k]) for w in WORDS])
    columns=[]
    for slot,a,b in product(range(4),repeat=3):
        column=[]
        for word in WORDS:
            replaced=list(word);replaced[slot]=b
            column.append(tensor[INDEX[tuple(replaced)]] if word[slot]==a else 0)
        columns.append(column)
    orbit=nmod_mat(columns,prime).transpose();tangent=nmod_mat(tangent,prime)
    assert tangent*orbit==nmod_mat(tangent.nrows(),orbit.ncols(),prime)
    opposite=[]
    for order in [(0,2,1,3),(1,3,0,2)]:
        flat=nmod_mat(16,16,[tensor[INDEX[tuple(word[order.index(j)] for j in range(4))]]
                             for word in WORDS],prime)
        opposite.append(flat.rank())
    return {'point_chart_ideal_equality':'exact over Q(i,sqrt(2))',
            'boundary_charts':boundary,'prime':prime,'top_kernel_dimension':1,
            'adjacent_ranks':cut_ranks,'affine_tangent_dimension_upper_bound':256-tangent.rank(),
            'affine_orbit_dimension_lower_bound':orbit.rank(),
            'opposite_rank_lower_bounds':opposite,
            'hypothesis':'Input is standard quadratic Koszul bilateral AS4; not checked by this script.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(args.input)},indent=2))
