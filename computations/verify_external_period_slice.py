#!/usr/bin/env python3
"""Curvilinear point support and four-shift normal characters for an external tensor.

Input: prime and 256 integer tensor coefficients. Supply the residue of i.
All four full affine projective charts are used for the point-scheme
cotangent bound; stratifying by earlier zero coordinates would not suffice.
The tangent computation uses both complete adjacent rank-six systems.
A characteristic-zero AS lift, smoothness, and finite projective group
must be justified separately in the manuscript. No private rows are saved.
"""
import argparse
from itertools import combinations, product
import json
from pathlib import Path

from flint import nmod_mat
import numpy as np
import sympy as sp


def certificate(data, i_residue):
    prime=data['prime']
    assert sp.isprime(prime) and 3<prime<1000000
    assert 0<i_residue<prime and (i_residue*i_residue+1)%prime==0
    assert len(data['tensor'])==256 and all(isinstance(v,int) for v in data['tensor'])
    w=np.array([v%prime for v in data['tensor']],dtype=np.int64)
    words=list(product(range(4),repeat=4));index={q:j for j,q in enumerate(words)}
    rotation=[index[q[1:]+q[:1]] for q in words]
    first=int(np.flatnonzero(w)[0]);eta=int(w[rotation[first]])*pow(int(w[first]),-1,prime)%prime
    assert (eta*eta+1)%prime==0 and np.all((w[rotation]-eta*w)%prime==0)
    linear=[]
    for axes in [(0,1,2,3),(1,2,3,0)]:
        cut=nmod_mat(16,16,[int(w[index[tuple(q[axes.index(j)] for j in range(4))]]) for q in words],prime)
        assert cut.rank()==6
        left,nl=cut.transpose().nullspace();right,nr=cut.nullspace();assert nl==nr==10
        linear.extend([[int(left[4*q[axes[0]]+q[axes[1]],a]*right[4*q[axes[2]]+q[axes[3]],b]) for q in words]
                       for a,b in product(range(10),repeat=2)])
    linear=nmod_mat(linear,prime);kernel,dimension=linear.nullspace();assert dimension==76
    tangent=np.array(kernel.table(),dtype=np.int64)[:,:dimension]
    orbit=np.array([[w[index[q[:slot]+(b,)+q[slot+1:]]] if q[slot]==a else 0
                     for slot,a,b in product(range(4),repeat=3)] for q in words],dtype=np.int64)
    def matrix(a):return nmod_mat(a.tolist(),prime)
    def sigma(a):return a[rotation]*pow(eta,-1,prime)%prime
    assert matrix(orbit).rank()==61
    assert linear*matrix(sigma(tangent))==nmod_mat(200,76,prime)
    assert matrix(np.concatenate((orbit,sigma(orbit)),axis=1)).rank()==61
    characters=[]
    for value in (1,i_residue,prime-1,-i_residue%prime):
        def project(a):
            answer=a.copy();b=a.copy()
            for j in range(1,4):
                b=sigma(b);answer=(answer+pow(value,-j,prime)*b)%prime
            return answer*pow(4,-1,prime)%prime
        t,o=matrix(project(tangent)).rank(),matrix(project(orbit)).rank()
        characters.append({'eigenvalue':value,'tangent':t,'orbit':o,'normal':t-o})
    assert sum(c['tangent'] for c in characters)==76
    assert sum(c['orbit'] for c in characters)==61
    assert [c['normal'] for c in characters] in ([3,2,6,4],[3,4,6,2])

    table,rank=nmod_mat(16,16,w.tolist(),prime).transpose().rref();assert rank==6
    x=sp.symbols('x0:4')
    evaluation=sp.Matrix(6,4,lambda a,b:sum(int(table[a,4*j+b])*x[j] for j in range(4)))
    minors=[sp.Poly(evaluation[list(rows),:].det(method='domain-ge'),*x,modulus=prime).as_expr()
            for rows in combinations(range(6),4)]
    charts=[]
    for chart in range(4):
        variables=[z for z in x if z!=x[chart]]
        basis=sp.groebner([f.subs(x[chart],1) for f in minors],*variables,modulus=prime)
        assert basis.is_zero_dimensional
        jacobian=sp.Matrix(list(basis)).jacobian(variables)
        two_minors=[sp.expand(jacobian.extract(a,b).det())
                    for a in combinations(range(len(basis)),2) for b in combinations(range(3),2)]
        bad=sp.groebner(list(basis)+two_minors,*variables,modulus=prime)
        assert list(bad)==[1]
        charts.append({'coordinate_set_to_one':chart,'other_coordinates_unrestricted':True,
                       'groebner_degrees':[sp.Poly(f,*variables).total_degree() for f in basis],
                       'cotangent_dimension_at_most_one':True})
    return {'prime':prime,'rotation_scalar':eta,'i_residue':i_residue,
            'affine_tangent_dimension':76,'affine_orbit_dimension':61,
            'normal_characters_order_one_i_minus_one_minus_i':characters,
            'fixed_normal_dimensions_one_step_two_step':[characters[0]['normal'],characters[0]['normal']+characters[2]['normal']],
            'full_affine_point_charts':charts,
            'scope':'Modular certificate. Characteristic-zero stability, character dimensions, '
                    'and reduced local period branches require the separate AS, lifting, finite-group, '
                    'and slice arguments in the manuscript.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    parser.add_argument('--i-residue',required=True,type=int)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(Path(args.input).read_text()),args.i_residue)},indent=2))
