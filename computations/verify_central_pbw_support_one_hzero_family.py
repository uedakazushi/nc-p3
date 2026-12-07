#!/usr/bin/env python3
"""Exact all-order rank-six family in the remaining h=0 four-plane."""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sympy as sp

import verify_central_pbw_rank_six_tangent as base
import verify_central_pbw_obstructions as old


def cyclic(word,sign=1):
    result=sp.zeros(256,1)
    for power in range(4):
        result[base.INDEX[word]]+=sign**power
        word=word[1:]+word[:1]
    return result


def gamma(matrix):
    return sp.Matrix(256,matrix.cols,lambda row,col:
        (-1)**(int(base.WORDS[row][1]==0)+int(base.WORDS[row][3]==0))*matrix[row,col])


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    s,A,B,m,n=sp.symbols('s A B m n')
    K=s*A*B
    equation=sp.expand((1-m*m)*(m*m-K)+m*m*n*n)
    c,d,k=m+n,m-n,1/m
    potential=-s*cyclic((0,0,0,3))-cyclic((0,3,3,3))-A*cyclic((1,1,1,2))-B*cyclic((1,2,2,2))
    for word in [(0,1,2,3),(0,2,1,3),(0,3,1,2),(0,3,2,1)]:potential+=cyclic(word)
    potential+=c*cyclic((0,1,3,2))+d*cyclic((0,2,3,1))
    for coefficient,left,right in [(s*A,0,1),(s*B,0,2),(A,1,3),(B,2,3)]:
        potential+=coefficient*(cyclic((left,left,right,right))+k*cyclic((left,right,left,right))/2)
    matrix=base.flatten(potential,(0,1),(2,3))
    parts=[[3,12,5,10,6,9,15,0],[1,4,14,11],[2,8,13,7]]
    assert sorted(sum(parts,[]))==list(range(16))
    for i,left in enumerate(parts):
        for j,right in enumerate(parts):
            if i!=j:assert matrix.extract(left,right)==sp.zeros(len(left),len(right))
    r1=sp.Matrix([1,1,-A,-B]);r2=sp.Matrix([1,1,-1,-s])
    central=sp.zeros(8)
    central[:4,4:]=r1*r2.T;central[4:,:4]=r2*r1.T
    assert matrix.extract(parts[0],parts[0])==central
    symmetric=sp.Matrix([[k,1],[1,k]])
    block1=sp.zeros(4);block1[:2,:2]=s*A*symmetric;block1[2:,2:]=B*symmetric
    block1[:2,2:]=sp.Matrix([[c,1],[1,d]]);block1[2:,:2]=block1[:2,2:].T
    block2=sp.zeros(4);block2[:2,:2]=s*B*symmetric;block2[2:,2:]=A*symmetric
    block2[:2,2:]=sp.Matrix([[d,1],[1,c]]);block2[2:,:2]=block2[:2,2:].T
    assert matrix.extract(parts[1],parts[1])==block1
    assert matrix.extract(parts[2],parts[2])==block2
    alpha,beta=(c-K*k)/(1-K),(k-c)/(1-K)
    delta,epsilon=(d-K*k)/(1-K),(k-d)/(1-K)
    relation_dicts=[{(3,0):1,(0,3):1,(1,1):-A,(2,2):-B},
                    {(1,2):1,(2,1):1,(3,3):-1,(0,0):-s},
                    {(1,0):1,(0,1):alpha,(3,2):B*beta},
                    {(2,3):1,(3,2):alpha,(0,1):s*A*beta},
                    {(2,0):1,(0,2):delta,(3,1):A*epsilon},
                    {(1,3):1,(3,1):delta,(0,2):s*B*epsilon}]
    relations=sp.zeros(16,6)
    for column,entries in enumerate(relation_dicts):
        for pair,value in entries.items():relations[4*pair[0]+pair[1],column]=value
    for block,part,columns in [(block1,parts[1],[2,3]),(block2,parts[2],[4,5])]:
        selected=block[:,[2,0]]
        normalized=selected*selected[[1,3],:].inv()
        assert (relations.extract(part,columns)-normalized).applyfunc(sp.factor)==sp.zeros(4,2)
    scale,zeta=sp.symbols('scale zeta',nonzero=True)
    torus_sub={s:scale**2*s,A:scale**-1*zeta**2*A,B:scale**-1*zeta**-2*B}
    for word,value in zip(base.WORDS,potential):
        assert sp.factor(value.subs(torus_sub,simultaneous=True)-scale**(word.count(0)-1)*zeta**(word.count(1)-word.count(2))*value)==0
    reflected=sp.zeros(256,1)
    letter_swap=(0,2,1,3)
    for word,value in zip(base.WORDS,potential):reflected[base.INDEX[tuple(letter_swap[i] for i in word)]]=value
    assert (reflected-potential.subs({A:B,B:A,n:-n},simultaneous=True)).applyfunc(sp.factor)==sp.zeros(256,1)
    determinants=[]
    for block in [block1,block2]:
        for rows in combinations(range(4),3):
            for columns in combinations(range(4),3):
                determinant=sp.factor(block.extract(rows,columns).det())
                numerator=sp.together(determinant).as_numer_denom()[0]
                assert sp.rem(numerator,equation,m)==0
                determinants.append(determinant)
    point={s:0,A:0,B:0,m:-1,n:0}
    assert sp.diff(equation,m).subs(point)==2
    assert matrix.subs(point).rank()==6
    raw=-gamma(potential)
    # The old conjugated rotation uses f=diag(-1,-1,-1,1), not the new root g.
    assert all((word.count(1)+word.count(2))%2==0 for word,value in zip(base.WORDS,potential) if value)
    assert (old.rotation(raw)-raw).applyfunc(sp.factor)==sp.zeros(256,1)
    original=base.potential([{((i+1)%3,(i+2)%3):1,((i+2)%3,(i+1)%3):1,(3,3):-int(i==0)} for i in range(3)])
    assert raw.subs(point)==original
    derivatives=raw.jacobian([s,A,B,n]).subs(point)
    z0=base.potential([{(0,0):1},{},{}])
    a=sp.zeros(256,1)
    for word,coefficient in {'1112':1,'1121':1,'1133':-1,'1211':1,'1313':1,'1331':-1,'2111':1,'3113':-1,'3131':1,'3311':-1}.items():
        a[base.INDEX[tuple(map(int,word))]]=coefficient
    permutation=(0,2,1,3)
    b=sp.zeros(256,1)
    for word in base.WORDS:b[base.INDEX[tuple(permutation[i] for i in word)]]=a[base.INDEX[word]]
    resonance=-3*derivatives[:,3]
    assert derivatives[:,0]==z0 and derivatives[:,1]==a and derivatives[:,2]==b
    # The resonance vector has only two nonzero cyclic-orbit coefficients.
    expected_resonance=3*gamma(cyclic((0,1,3,2))-cyclic((0,2,3,1)))
    assert resonance==expected_resonance
    # Independently regenerate the exact y and d representatives from the
    # frozen nineteen-dimensional certificate, without reading its JSON.
    squarefree_words=[(0,1,2,3),(0,1,3,2),(0,2,1,3),
                      (0,2,3,1),(0,3,1,2),(0,3,2,1)]
    squarefree=sp.Matrix.hstack(*(cyclic(word,-1) for word in squarefree_words))
    old_y=squarefree*sp.Matrix([-1,1,1,-1,-1,1])
    old_d=squarefree*sp.Matrix([1,2,-1,-2,1,-1])/4
    assert resonance==old_y+4*old_d
    orbit=old.orbit_matrix(original)
    assert orbit.row_join(derivatives).rank()==63
    result={'status':'PASS','coefficient_equation':str(equation),'base_point':{str(key):value for key,value in point.items()},
            'implicit_derivative_m':2,'cyclic_orbit_count':18,'flattening_block_sizes':[8,4,4],
            'base_block_ranks':[central.subs(point).rank(),block1.subs(point).rank(),block2.subs(point).rank()],
            'three_by_three_minors_verified':len(determinants),'full_rank_at_base':6,
            'tangent_parameters':['s','A','B','n'],'tangent_directions':['z0','z5','z6','-(y+4d)/3'],
            'rank_mod_orbit':4,'first_order_minor':'-1/3',
            'resonance_matches_original_y_plus_4d':True,
            'fixed_raw_root':'diag(-1,1,1,1)',
            'residual_H_action_verified':True,
            'mixed_xy_parity_even':True,'old_conjugated_rotation_Gamma_fixed':True,
            'six_relation_basis':[{''.join(map(str,pair)):str(value) for pair,value in relation.items()} for relation in relation_dicts],
            'scope':'Exact all-order rank-six and cyclic graded finite-Frobenius germ. All-degree AS regularity and Sklyanin identification require separate input.',
            'potential':{''.join(map(str,word)):str(value) for word,value in zip(base.WORDS,potential) if value}}
    if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({key:value for key,value in result.items() if key!='potential'},separators=(',',':')))


if __name__=='__main__':main()
