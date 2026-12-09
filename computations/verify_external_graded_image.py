#!/usr/bin/env python3
"""Exact structural certificates for externally supplied graded images.

mode=central_potential: six relation rows, a graded automorphism matrix,
central_index and ore_index. Verify the right twist, a central generator,
a ternary Ore quotient over a commutative plane, a cyclic cubic top, and
symmetric central PBW correction. The manuscript supplies the all-degree
Ore/PBW theorem and target-component inclusion.

mode=tensor_family: symbols and 256 tensor expressions. Compute the full
four-position orbit rank and the rank after adjoining every family
partial derivative over Q(i)(symbols). Optional point checks the special ranks. This is an image-rank certificate,
not an AS test or proof that a supplied family dominates an external source.
mode=cyclic_tangent: prime/tensor, fixed primitive-scalar tangent bound.
mode=diagonal_stabilizer: exact Q(i) tensor, character-lattice Smith invariants
of the diagonal subgroup in the supplied bases, not the full stabilizer.
mode=diagonal_quantum_obstruction: a rational tensor family whose 24
permutation coefficients have constant nonzero ratios and two opposite
repeated multidegrees have constant nonzero product relative to their
square. Certifies the valuative obstruction in the manuscript, not the
absence of arbitrary changes of bases or component incidence.
No private coefficient tables are stored or printed.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import sympy as sp


def parse_matrix(rows):
    m=sp.Matrix([[sp.sympify(v)for v in row]for row in rows])
    assert all(not v.has(sp.Float)for v in m)
    return m


def rank(m,field=sp.QQ_I):return m.to_DM().convert_to(field).rank()


def same_rows(a,b):
    assert rank(a)==rank(b)==rank(a.col_join(b))


def central_potential(data):
    R=parse_matrix(data['relations']);g=parse_matrix(data['automorphism'])
    assert R.shape==(6,16) and g.shape==(4,4) and rank(R)==6 and g.det()!=0
    same_rows(R,R*sp.kronecker_product(g,g).T)
    R=R*sp.kronecker_product(sp.eye(4),g.inv()).T
    c=data['central_index'];a=data['ore_index'];assert c!=a and c in range(4) and a in range(4)
    ternary=[j for j in range(4)if j!=c];plane=[j for j in ternary if j!=a]
    comm=sp.zeros(3,16)
    for n,j in enumerate(ternary):comm[n,4*c+j]=1;comm[n,4*j+c]=-1
    assert rank(R.col_join(comm))==6
    # Reduce central mixed words to x_j*c, retaining all central corrections.
    compressed=sp.zeros(6,13)
    for row in range(6):
        for j,k in product(range(4),repeat=2):
            column=(12 if j==k==c else 9+ternary.index(k if j==c else j)
                    if c in (j,k) else 3*ternary.index(j)+ternary.index(k))
            compressed[row,column]+=R[row,4*j+k]
    assert rank(compressed)==3
    basis=list(compressed.T.rref()[1]);lift=compressed[basis,:];Q=lift[:,:9]
    assert rank(Q)==3
    u,v=map(ternary.index,plane);o=ternary.index(a)
    pivots=[3*v+u,3*o+u,3*o+v];monic=Q[:,pivots].inv()*Q
    expected=sp.zeros(1,9);expected[0,3*v+u]=1;expected[0,3*u+v]=-1
    assert monic[0,:]==expected
    variables=sp.symbols('p q');derivations=[]
    for n,j in enumerate([u,v],1):
        row=monic[n,:].copy();row[3*o+j]-=1;row[3*j+o]+=1
        assert all(row[3*b+d]==0 for b,d in product(range(3),repeat=2)if o in (b,d))
        F=-sum(row[3*b+d]*variables[[u,v].index(b)]*variables[[u,v].index(d)]for b,d in product([u,v],repeat=2))
        derivations.append(sp.expand(F))
    divergence=sp.expand(sum(sp.diff(F,x)for F,x in zip(derivations,variables)));assert divergence==0
    # Compute the actual cubic intersection, using every annihilator equation.
    annihilator=sp.Matrix.hstack(*Q.nullspace());assert annihilator.shape==(9,6)
    words=list(product(range(3),repeat=3));equations=[]
    for position,column,outside in product(range(2),range(6),range(3)):
        equations.append([annihilator[3*w[position]+w[position+1],column]if w[2 if position==0 else 0]==outside else 0 for w in words])
    kernel=sp.Matrix(equations).nullspace();assert len(kernel)==1
    w=kernel[0];index={q:j for j,q in enumerate(words)}
    assert all(w[index[q]]==w[index[q[1:]+q[:1]]]for q in words)
    cyclic_rows=w.reshape(3,9);assert rank(cyclic_rows)==3
    qcols=list(Q.rref()[1]);coefficient=cyclic_rows[:,qcols]*Q[:,qcols].inv()
    assert coefficient*Q==cyclic_rows
    moved=coefficient*lift;N=-moved[:,9:12]
    assert N==N.T
    return {'mode':'central_potential','coefficient_field':'Q(i)',
            'graded_automorphism':'verified','central_twist':'verified',
            'ternary_quotient':'Ore extension of a commutative polynomial plane',
            'derivation_divergence':0,'cyclic_cubic_kernel_dimension':1,
            'central_PBW_linear_matrix_symmetric':True,
            'central_PBW_linear_matrix_zero':N==sp.zeros(3)}


def tensor_family(data):
    symbols=tuple(sp.Symbol(x)for x in data['symbols']);assert symbols
    w=[sp.sympify(v,locals={str(x):x for x in symbols})for v in data['tensor']]
    assert len(w)==256 and all(not v.has(sp.Float) and v.free_symbols<=set(symbols)for v in w)
    field=sp.QQ_I.frac_field(*symbols);words=list(product(range(4),repeat=4));index={q:j for j,q in enumerate(words)}
    orbit=sp.Matrix([[w[index[q[:slot]+(b,)+q[slot+1:]]]if q[slot]==a else 0
                      for slot,a,b in product(range(4),repeat=3)]for q in words])
    derivatives=sp.Matrix(w).jacobian(symbols)
    result={'mode':'tensor_family','coefficient_field':str(field),'affine_orbit_rank':rank(orbit,field),
            'affine_orbit_and_family_rank':rank(orbit.row_join(derivatives),field)}
    if 'point' in data:
        point={x:sp.sympify(data['point'][str(x)])for x in symbols}
        result['special_affine_orbit_rank']=rank(orbit.subs(point))
        result['special_affine_orbit_and_family_rank']=rank(orbit.row_join(derivatives).subs(point))
    return result


def cyclic_tangent(data):
    from flint import nmod_mat
    prime=data['prime'];w=data['tensor']
    assert sp.isprime(prime) and prime>3 and len(w)==256 and all(isinstance(v,int)for v in w)
    words=list(product(range(4),repeat=4));index={q:j for j,q in enumerate(words)}
    first=next(j for j,c in enumerate(w)if c%prime)
    phase=w[index[words[first][1:]+words[first][:1]]]*pow(w[first],-1,prime)%prime
    assert phase*phase%prime==prime-1
    assert all((w[index[q[1:]+q[:1]]]-phase*w[index[q]])%prime==0 for q in words)
    M=nmod_mat(16,16,w,prime);assert M.rank()==6
    U,nu=M.transpose().nullspace();V,nv=M.nullspace();assert nu==nv==10
    L=nmod_mat([[int(U[4*q[0]+q[1],a]*V[4*q[2]+q[3],b])for q in words]for a,b in product(range(10),repeat=2)],prime)
    columns=[];seen=set()
    for q in words:
        if q in seen:continue
        orbit=[q[j:]+q[:j]for j in range(4)];seen.update(orbit)
        if len(set(orbit))!=4:continue
        column=[0]*256
        for j,z in enumerate(orbit):column[index[z]]=pow(phase,j,prime)
        columns.append(column)
    C=nmod_mat(columns,prime).transpose();assert C.ncols()==60
    O=nmod_mat([[sum(w[index[q[:slot]+(b,)+q[slot+1:]]]if q[slot]==a else 0 for slot in range(4))for a,b in product(range(4),repeat=2)]for q in words],prime)
    assert L*O==nmod_mat(100,16,prime)
    return {'mode':'cyclic_tangent','prime':prime,'rotation_phase':phase,
            'affine_cyclic_tangent_dimension_upper_bound':60-(L*C).rank(),
            'affine_ordinary_orbit_dimension_lower_bound':O.rank(),
            'scope':'Fixed primitive scalar rotation only; lifting and component lower bounds must be supplied separately.'}


def diagonal_stabilizer(data):
    from sympy.matrices.normalforms import smith_normal_form
    w=[sp.sympify(v)for v in data['tensor']];assert len(w)==256
    assert all(not c.has(sp.Float) and not c.free_symbols for c in w)
    for c in w:sp.QQ_I.from_sympy(c)
    support=[q for q,c in zip(product(range(4),repeat=4),w)if c!=0];assert support
    weights=sp.Matrix([[int(q[p]==a)for p in range(4)for a in range(3)]for q in support])
    A=weights[1:,:]-sp.ones(len(support)-1,1)*weights[0,:]
    diagonal=smith_normal_form(A,domain=sp.ZZ)
    values=[abs(int(diagonal[j,j]))for j in range(min(diagonal.shape))]
    return {'mode':'diagonal_stabilizer','support_size':len(support),
            'projective_diagonal_torus_dimension':12-sum(v!=0 for v in values),
            'finite_diagonal_invariant_factors':[v for v in values if v>1],
            'scope':'Diagonal subgroup in these fixed four bases only; not the full indexed stabilizer.'}


def diagonal_quantum_obstruction(data):
    symbols=[sp.Symbol(z)for z in data['symbols']]
    field=sp.QQ_I.frac_field(*symbols)
    w=[sp.sympify(v,locals={str(z):z for z in symbols})for v in data['tensor']]
    assert len(w)==256 and all(not v.has(sp.Float) and v.free_symbols<=set(symbols)for v in w)
    for v in w:field.from_sympy(v)
    words=list(product(range(4),repeat=4))
    reference=w[words.index((0,1,2,3))];assert reference!=0
    def nonzero_constant(expression):
        value=sp.cancel(expression)
        return value!=0 and not value.free_symbols
    permutations=[j for j,q in enumerate(words)if len(set(q))==4]
    assert len(permutations)==24
    assert all(nonzero_constant(w[j]/reference)for j in permutations)
    repeated=[j for j,q in enumerate(words)if w[j]!=0 and sorted(q.count(a)for a in range(4))==[0,1,1,2]]
    witness=None
    for a in repeated:
        for b in repeated:
            if all(words[a].count(j)+words[b].count(j)==2 for j in range(4)) and nonzero_constant(w[a]*w[b]/reference**2):
                witness=(words[a],words[b]);break
        if witness:break
    assert witness is not None
    return {'mode':'diagonal_quantum_obstruction','coefficient_field':str(field),
            'nonzero_proportional_permutation_coefficients':24,
            'opposite_repeated_multidegrees':[[q.count(a)for a in range(4)]for q in witness],
            'normalized_product':'nonzero constant, exact',
            'scope':'No parameter arc plus four diagonal changes in these bases can limit to a full permutation-support quantum tensor. Non-diagonal changes and component incidence remain open.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--input',required=True)
    args=parser.parse_args();data=json.loads(Path(args.input).read_text())
    method={'central_potential':central_potential,'tensor_family':tensor_family,'cyclic_tangent':cyclic_tangent,
            'diagonal_stabilizer':diagonal_stabilizer,
            'diagonal_quantum_obstruction':diagonal_quantum_obstruction}[data['mode']]
    print(json.dumps({'status':'PASS',**method(data)},indent=2))
