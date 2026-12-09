#!/usr/bin/env python3
"""Universal contraction obstruction for transverse positive parent planes.

Reconstruct the entire primitive cyclic tensor space from its defining
linear equations. No external family or coefficient table is an input.
The Pfaffian and determinant identities imply the manuscript's assertion
for every rank-six tensor in the stated marked open set, including all
special parameter values. They do not classify its boundary or prove AS.
"""
from functools import cache
from itertools import product
import json
import sympy as sp


def check(phase):
    words=list(product(range(4),repeat=4));index={q:j for j,q in enumerate(words)}
    seen=set();basis=[]
    for word in words:
        if word in seen:continue
        orbit=[word[j:]+word[:j]for j in range(4)];seen.update(orbit)
        if len(set(orbit))!=4:continue
        column=sp.zeros(256,1)
        for j,q in enumerate(orbit):column[index[q]]=phase**j
        basis.append(column)
    assert len(basis)==60
    B=sp.Matrix.hstack(*basis)
    # Right apolar relations: u^2, uv-phase*vu, s^2, st-phase*ts.
    E=sp.eye(16)
    relations=sp.Matrix.hstack(E[:,0],E[:,1]-phase*E[:,4],E[:,10],E[:,11]-phase*E[:,14])
    equations=sp.Matrix.hstack(*[(c.reshape(16,16)*relations).reshape(64,1)for c in basis])
    kernel=sp.Matrix.hstack(*equations.nullspace());assert kernel.cols==20
    coefficients=sp.symbols('c:20');tensor=B*kernel*sp.Matrix(coefficients)
    M=tensor.reshape(16,16)
    alpha=M[2,3];beta=M[1,6];chi=M[2,6];gamma=M[1,11]/phase;delta=M[3,14]
    @cache
    def pf(indices):
        if not indices:return sp.S.One
        return sp.expand(sum((-1)**(j+1)*M[indices[0],indices[j]]*
                             pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))))
    six=(2,3,8,9,1,11)
    assert sp.expand(pf(six)-alpha*chi*gamma)==0
    assert sp.expand(pf(six+(6,12))-2*alpha*chi*(delta*beta-gamma**2))==0
    rows=[(0,1,1),(0,1,2),(0,2,0),(0,2,3)]
    D=sp.Matrix([[tensor[index[(j,a,b,c)]]-tensor[index[(j,c,a,b)]]for j in range(4)]
                 for a,b,c in rows])
    assert sp.expand(D.det()+2*alpha**2*beta**2)==0
    return {'rotation_scalar':str(phase),'parent_linear_space_dimension':20,
            'six_word_pfaffian':'alpha*chi*gamma',
            'eight_word_pfaffian':'2*alpha*chi*(delta*beta-gamma**2)',
            'contraction_minor':'-2*alpha^2*beta^2',
            'scope':'Universal identities; rank six and nonzero six-word Pfaffian imply injective cyclic-contraction defect.'}


if __name__=='__main__':
    print(json.dumps({'status':'PASS','coefficient_field':'Q(i)',
                      'cases':[check(sp.I),check(-sp.I)]},indent=2))
