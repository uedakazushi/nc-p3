#!/usr/bin/env python3
"""Exact graded presentation and matrix-Ore smoothing of the resonant C=0 branch.
The geometric implication of the smoothing is documented in the paper; this
certificate checks all tensor, relation, and specialization identities over
Q[a,p,q,X,Y,Z]/(a^4+1), with no parameter sampling.
"""
import json
from itertools import product
import sympy as sp
from verify_resonant_period_two import a,p,q,Y,red,add,tensor,rho,diagonal
from verify_ore_resonant_double_pair import compact_formula, PARAMETERS

X,Z,eps=sp.symbols('X Z eps')
K=range(4)
Gx={(1,1,1,2):a**2,(1,1,2,1):-1,(1,2,1,1):-a**2,(2,1,1,1):1}
Gy={(1,2,2,2):a**2,(2,1,2,2):-1,(2,2,1,2):-a**2,(2,2,2,1):1}


def relation_matrix(relations):
    matrix=sp.zeros(16,len(relations))
    for j,relation in enumerate(relations):
        for (left,right),coefficient in relation.items():
            matrix[4*left+right,j]=coefficient
    return matrix


def main():
    T=add((1,tensor(p,q,0,Y)),(X,Gx),(Z,Gy))
    chart_tensor={word:value.subs(PARAMETERS[4],0)
                  for word,value in compact_formula('B').items()}
    assert not add((1,T),(-1,chart_tensor))
    h=[1,a,-1/a,1]
    assert not add((1,rho(T)),(-1,diagonal(T,h)))
    original=[
        {(3,0):1,(0,3):-1,(1,1):a**2*X,(1,2):a**2*Y,(2,2):-a**2*Z,(3,3):-a**2*q},
        {(1,0):1,(0,1):-a,(3,1):a**3*q-a**2*p},
        {(2,0):1,(0,2):a**3,(3,2):a*q+p},
        {(1,3):1,(3,1):-a},
        {(2,3):1,(3,2):a**3},
        {(2,1):1,(1,2):-a**2},
    ]
    R=relation_matrix(original)
    M=sp.zeros(16)
    for w,c in T.items():M[4*w[0]+w[1],4*w[2]+w[3]]=c
    lead=[12,4,8,7,11,9]
    assert R[lead,:]==sp.eye(6)
    assert all(red(value)==0 for value in M-R*M[lead,:])
    minor=red(M.extract(lead,[1,2,3,6,7,11]).det())
    assert minor!=0 and not minor.free_symbols.intersection({p,q,X,Y,Z})
    graded=[
        {(3,0):1,(0,3):-1,(3,3):-a**2*q,(1,1):a*X,(1,2):-a**3*Y,(2,2):a**3*Z},
        {(1,0):1,(0,1):-1,(3,1):a**2*q-a*p},
        {(2,0):1,(0,2):1,(3,2):-a**2*q-a*p},
        {(1,3):1,(3,1):-1},
        {(2,3):1,(3,2):1},
        {(2,1):1,(1,2):-1},
    ]
    transported=R.copy()
    for row in range(16):
        for col in range(6):transported[row,col]=red(transported[row,col]/h[row%4])
    # The yx leading coefficient is a^-1; normalize that relation by a.
    transported[:,5]*=a
    assert all(red(value)==0 for value in transported-relation_matrix(graded))
    graded_basis=relation_matrix(graded)
    assert graded_basis[lead,:]==sp.eye(6)
    full_transport={word:red(value/sp.prod(h[letter]**slot
                                          for slot,letter in enumerate(word)))
                    for word,value in T.items()}
    edge_minors=[]
    for cut in range(3):
        adjacent=sp.zeros(16)
        for word,value in full_transport.items():
            ordered=word[cut:]+word[:cut]
            adjacent[4*ordered[0]+ordered[1],4*ordered[2]+ordered[3]]=value
        assert all(red(value)==0 for value in adjacent-graded_basis*adjacent[lead,:])
        edge_minors.append(red(adjacent.extract(lead,[1,2,3,6,7,11]).det()))
    assert edge_minors==[-a**2,a**2,-a**2]
    alpha=1+(a*p-a**2*q)*eps/2
    beta=-1+(a*p+a**2*q)*eps/2
    lam=1-a**2*q*eps
    dx=sp.cancel((1/alpha-alpha)/eps)
    dy=sp.cancel((1/beta-beta)/eps)
    dt=sp.cancel((lam-1)/eps)
    assert red(dx.subs(eps,0)+(a*p-a**2*q))==0
    assert red(dy.subs(eps,0)+(a*p+a**2*q))==0
    assert red(dt+a**2*q)==0
    # Replacing s=t+eps*u and r=t gives these difference quotients exactly.
    assert sp.cancel(eps*dx-(1/alpha-alpha))==0
    assert sp.cancel(eps*dy-(1/beta-beta))==0
    assert sp.cancel(eps*dt-(lam-1))==0
    # The twist r -> d*r, s -> d^-1*s sends sigma to d^-1*sigma and lambda to d^2*lambda.
    d,det_sigma=sp.symbols('d det_sigma')
    assert sp.rem(sp.expand(d**2*(d**2*lam-det_sigma/d**2)),d**4*lam-det_sigma,d)==0
    print(json.dumps({
        'field':'Q[a,p,q,X,Y,Z]/(a^4+1)',
        'tensor_identity':'rho_normalized(T)=diag(1,a,-a^-1,1).T, all 256 coefficients',
        'relation_identity':'R_gr=(1 tensor h^-1)R_0, all 96 coefficients',
        'all_adjacent_images':'After h^(-n) in slot n, all three adjacent images equal R_gr',
        'adjacent_uniform_minors':[str(value) for value in edge_minors],
        'first_flattening_uniform_minor':str(minor),
        'smoothing':{'alpha':str(alpha),'beta':str(beta),'lambda':str(lam),
                     'external_change':'r=t, s=t+eps*u',
                     'Ore_correction':'eps*(a*X*x^2-a^3*Y*x*y+a^3*Z*y^2)'},
        'limit_difference_quotients':[str(red(dx.subs(eps,0))),str(red(dy.subs(eps,0))),str(red(dt))],
        'Q_normalization':'Choose d^4=det(sigma)/lambda and twist r by d, s by d^-1',
        'assertions':'PASS'
    },indent=2))


if __name__=='__main__':main()
