#!/usr/bin/env python3
"""Exact chart symmetries for the complete resonant mixed open CY!=0.

No numerical specialization: all identities hold over Q[a]/(a^4+1).
The H-equivariant formal-slice bridge and orbit completeness are proved in TeX.
"""
import json
from itertools import product
import sympy as sp
from verify_ore_resonant_double_pair import A_ROOT, PARAMETERS, compact_formula
from verify_resonant_period_two import clean, difference, gauge, diagonal, invol, rho

a=A_ROOT
p,q,A,B,C,X,Y,Z=PARAMETERS
theta,v=sp.symbols('theta v')
BASE=compact_formula('B')


def mixed(pv=p,cv=C,xv=X,yv=Y,zv=Z):
    substitutions={p:pv,q:cv*yv/2,C:cv,X:xv,Y:yv,Z:zv}
    return clean({word:value.subs(substitutions,simultaneous=True) for word,value in BASE.items()})


def normalized(theta_value=theta,xv=X,zv=Z):
    return mixed(theta_value-a/2,1,xv,1,zv)


def verify_transformations():
    tensor=mixed()
    s_target=mixed(-p,C,-a**2*Z,-Y,a**2*X)
    rho_target=mixed(p+a*C*Y,C,a**2*X,-Y,-a**2*Z)
    assert not difference(invol(tensor),gauge(s_target,[-2*a**2*C*Y]*3+[0]))
    assert not difference(rho(tensor),gauge(rho_target,[-a**2*C*Y]*2+[0,0]))
    assert not difference(invol(invol(tensor)),tensor)
    assert not difference(rho(rho(tensor)),
                          gauge(mixed(p,C,-X,Y,-Z),[0,a**2*C*Y,0,-a**2*C*Y]))
    # All diagonal actions are normalized by the background volume character.
    assert not difference(diagonal(tensor,[C*Y,C,1,1]),
                          mixed(p/(C*Y),1,C*X/Y,1,Z/(C*Y)))
    normal=normalized()
    assert not difference(diagonal(normal,[1,v,1/v,1]),normalized(theta,v**2*X,Z/v**2))
    assert not difference(diagonal(invol(normal),[-1,1,1,1]),
                          gauge(normalized(theta,a**2*Z,-a**2*X),[2*a**2]*3+[0]))
    assert not difference(rho(normal),
                          gauge(diagonal(normalized(-theta),[-1,1/a,a,1]),[-a**2,-a**2,0,0]))
    return {'s_chart':'(p,C,X,Y,Z)->(-p,C,-a^2*Z,-Y,a^2*X)',
            's_gauge':'u->u-2*a^2*C*Y*t in slots0,1,2',
            'rho_chart':'(p,C,X,Y,Z)->(p+a*C*Y,C,a^2*X,-Y,-a^2*Z)',
            'rho_gauge':'u->u-a^2*C*Y*t in slots0,1',
            'normalization':'C=Y=1; p->p/(CY), X->CX/Y, Z->Z/(CY)',
            'normalized_s':'(theta,X,Z)->(theta,a^2*Z,-a^2*X)',
            'normalized_rho':'(theta,X,Z)->(-theta,X,Z) up to explicit invertible four-slot maps'}


def verify_coordinate_degrees():
    root=(-1,0,0,1)
    weights=[root,root,(0,-1,-1,2),(-1,2,0,-1),(-1,1,1,-1),(-1,0,2,-1)]
    names=['p','q','C','X','Y','Z']
    lam=(0,2,2,3)
    degrees=[sum(x*y for x,y in zip(weight,lam)) for weight in weights]
    assert degrees==[3,3,2,1,1,1]
    monomials={weight:[] for weight in set(weights)}
    for powers in product(range(4),repeat=6):
        if not 0<sum(x*y for x,y in zip(powers,degrees))<=3:continue
        weight=tuple(sum(powers[j]*weights[j][i] for j in range(6)) for i in range(4))
        if weight in monomials:monomials[weight].append(powers)
    single=lambda j:tuple(int(i==j) for i in range(6))
    assert set(monomials[root])=={single(0),single(1),(0,0,1,0,1,0)}
    for j in range(2,6):assert monomials[weights[j]]==[single(j)]
    return {'positive_degrees':dict(zip(names,degrees)),
            'only_nonlinear_minimal_coordinate_term':'C*Y in the two root coordinates',
            'corrected_coordinates':['p+a*C*Y/2','q-C*Y/2','C','X','Y','Z']}


def main():
    transformations=verify_transformations()
    coordinates=verify_coordinate_degrees()
    print(json.dumps({'status':'PASS','field':'Q[a]/(a^4+1)',
                      'transformations':transformations,'coordinate_degrees':coordinates,
                      'classification':'normal forms W^0_theta (X=Z=0), W^1_(theta,mu) (X=1,Z=mu); no identifications',
                      'scope':'Exact tensors, invertible gauges and weight exclusions; the H-slice orbit argument is in the paper.'},separators=(',',':')))


if __name__=='__main__':main()
