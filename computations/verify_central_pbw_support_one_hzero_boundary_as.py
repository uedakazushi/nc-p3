#!/usr/bin/env python3
"""Exact Ore and symmetric-twist checks on n=0 or s*A*B=0.

This finite check supports the direct boundary proofs.  It neither assumes
Stafford's AS theorem nor asserts a uniform AS-open on the whole source.
"""
import argparse
import json
from functools import lru_cache
from pathlib import Path
import sympy as sp


def clean(poly):
    return {word:sp.factor(value) for word,value in poly.items() if sp.factor(value)!=0}


def add(*polys):
    result={}
    for poly in polys:
        for word,value in poly.items():result[word]=result.get(word,0)+value
    return clean(result)


def scale(poly,scalar):return clean({word:scalar*value for word,value in poly.items()})


def multiply(left,right):
    result={}
    for word,a in left.items():
        for tail,b in right.items():result[word+tail]=result.get(word+tail,0)+a*b
    return clean(result)


def normalizer(rules):
    @lru_cache(None)
    def word_normal(word):
        for position in range(len(word)-1):
            pair=word[position:position+2]
            if pair in rules:
                return add(*(scale(word_normal(word[:position]+replacement+word[position+2:]),value)
                             for replacement,value in rules[pair].items()))
        return {word:sp.Integer(1)}
    return lambda poly:add(*(scale(word_normal(word),value) for word,value in poly.items()))


def verify_ore_extension(rules,sigma,delta):
    normal=normalizer(rules)
    relations=[add({pair:1},scale(rhs,-1)) for pair,rhs in rules.items()]
    def sig(poly):
        return {word:value*sp.prod(sigma[letter] for letter in word) for word,value in poly.items()}
    def deriv(poly):
        result={}
        for word,value in poly.items():
            for position,letter in enumerate(word):
                prefix={word[:position]:value*sp.prod(sigma[i] for i in word[:position])}
                suffix={word[position+1:]:1}
                result=add(result,multiply(multiply(prefix,delta[letter]),suffix))
        return normal(result)
    for relation in relations:
        assert normal(sig(relation))=={}
        assert deriv(relation)=={}
    # The only cubic overlap in each triangular three-generator base.
    left=normal(multiply(rules[(2,1)],{(0,):1}))
    right=normal(multiply({(2,):1},rules[(1,0)]))
    assert left==right
    return len(relations)


def columns(relations):
    return sp.Matrix.hstack(*(sp.Matrix([rel.get((i,j),0) for i in range(4) for j in range(4)])
                              for rel in relations))


def check_span(source,target):
    source,target=columns(source),columns(target)
    rows=[12,6,4,11,8,7]
    assert source[rows,:].det()==1
    coefficients=source[rows,:].inv()*target[rows,:]
    assert all(sp.factor(value)==0 for value in target-source*coefficients)
    determinant=sp.factor(coefficients.det())
    assert determinant!=0
    return str(determinant)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    q=sp.symbols('q',nonzero=True)
    s,A,B=sp.symbols('s A B')
    kappa=(q*q-1)/(q*q+1)
    m=-(q+1/q)/2
    n=(-q+1/q)/2
    assert sp.factor((1-m*m)*m*m+m*m*n*n)==0
    coefficient_k=1/m
    assert sp.factor((coefficient_k+q)/q-kappa)==0
    assert sp.factor(q*(coefficient_k+1/q)+kappa)==0
    # First three-generator base has ordered letters (t,x,y).
    rules_szero={(1,0):{(0,1):1/q},
                 (2,0):{(0,2):q},
                 (2,1):{(1,2):-1,(0,0):1}}
    checks_szero=verify_ore_extension(
        rules_szero,[-1,1/q,q],
        [{(1,1):A,(2,2):B},{(0,2):B*kappa},{(0,1):-A*kappa}])
    # Second base has ordered letters (y,u,t); the last Ore letter is x.
    rules_Azero={(1,0):{(0,1):q},
                 (2,0):{(0,2):1/q},
                 (2,1):{(1,2):-1,(0,0):B}}
    checks_Azero=verify_ore_extension(
        rules_Azero,[-1,q,1/q],
        [{(2,2):1,(1,1):s},{(0,2):-B*kappa},{(0,1):s*B*kappa}])
    # The original six relations, with letters (u,x,y,t), on K=0.
    def source(svalue,Avalue,Bvalue):
        return [{(3,0):1,(0,3):1,(1,1):-Avalue,(2,2):-Bvalue},
                {(1,2):1,(2,1):1,(3,3):-1,(0,0):-svalue},
                {(1,0):1,(0,1):-q,(3,2):Bvalue*q*kappa},
                {(2,3):1,(3,2):-q,(0,1):svalue*Avalue*q*kappa},
                {(2,0):1,(0,2):-1/q,(3,1):-Avalue*kappa/q},
                {(1,3):1,(3,1):-1/q,(0,2):-svalue*Bvalue*kappa/q}]
    ore_szero=[{(1,3):1,(3,1):-1/q},
               {(2,3):1,(3,2):-q},
               {(2,1):1,(1,2):1,(3,3):-1},
               {(0,3):1,(3,0):1,(1,1):-A,(2,2):-B},
               {(0,1):1,(1,0):-1/q,(3,2):-B*kappa},
               {(0,2):1,(2,0):-q,(3,1):A*kappa}]
    ore_Azero=[{(0,2):1,(2,0):-q},
               {(3,2):1,(2,3):-1/q},
               {(3,0):1,(0,3):1,(2,2):-B},
               {(1,2):1,(2,1):1,(3,3):-1,(0,0):-s},
               {(1,0):1,(0,1):-q,(2,3):B*kappa},
               {(1,3):1,(3,1):-1/q,(2,0):-s*B*kappa}]
    sdet=check_span(source(0,A,B),ore_szero)
    Adet=check_span(source(s,0,B),ore_Azero)
    # On n=0,m=-1, the sign automorphism makes all six relations symmetric.
    clifford=[{(3,0):1,(0,3):1,(1,1):-A,(2,2):-B},
              {(1,2):1,(2,1):1,(3,3):-1,(0,0):-s},
              {(1,0):1,(0,1):-1},{(2,3):1,(3,2):-1},
              {(2,0):1,(0,2):-1},{(1,3):1,(3,1):-1}]
    signs=[-1,1,1,-1]
    for rel in clifford:
        matrix=sp.Matrix(4,4,lambda i,j:rel.get((i,j),0)*signs[j])
        assert matrix==matrix.T
        # Simultaneous action preserves each original relation up to sign.
        weights={signs[i]*signs[j] for (i,j),value in rel.items() if value!=0}
        assert len(weights)==1
    result={'status':'PASS',
            'K_zero_parameterization':{'m':str(m),'n':str(n),'q':'-(m+n)'},
            'ore_sigma_relation_checks':checks_szero+checks_Azero,
            'ore_delta_relation_checks':checks_szero+checks_Azero,
            'base_cubic_overlap_checks':2,
            'six_relation_change_determinants':{'s_zero':sdet,'A_zero':Adet},
            'B_zero':'obtained by x/y reflection, A/B exchange and q inversion',
            'n_zero_symmetric_twist':'diag(-1,1,1,-1)',
            'scope':'Direct boundary AS proofs use iterated Ore and symmetric complete intersections; no Stafford AS input.'}
    if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,separators=(',',':')))


if __name__=='__main__':main()
