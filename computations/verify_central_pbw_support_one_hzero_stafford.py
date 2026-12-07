#!/usr/bin/env python3
"""Exact generic relation-space comparison with Stafford's S_infinity.

This is a new research check; it does not edit the frozen h=0 family.
The square roots p,q are handled in their algebraic coefficient field.
"""
from pathlib import Path
import argparse
import json
import sympy as sp


def relation(terms):
    return sp.Matrix(4,4,lambda i,j:terms.get((i,j),0))


def flatten(matrix):
    return sp.Matrix(list(matrix))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    L,M,p,q=sp.symbols('L M p q')
    lam,mu=(L+1)/(L-1),(M+1)/(M-1)
    r=(L-M)*(L*M+1)/((L+M)*(L*M-1))
    a,b=(lam+mu)/2,(lam-mu)/(2*r)
    d,e=(1/lam+1/mu)/2,(1/lam-1/mu)/(2*r)
    K=r*r
    k=sp.factor(a+b)
    assert sp.factor(k-d-e)==0
    m=1/k
    c=(1-K)*a+K*k
    dd=(1-K)*d+K*k
    n=sp.factor((c-dd)/2)
    assert sp.factor(c+dd-2*m)==0
    assert sp.factor((1-m*m)*(m*m-K)+m*m*n*n)==0
    inverse_L=sp.factor((m+1)*(m+r)/(m*n))
    inverse_M=sp.factor((m+1)*(m-r)/(m*n))
    assert sp.factor(inverse_L-L)==0
    assert sp.factor(inverse_M-M)==0
    parameter_jacobian=sp.factor(sp.det(sp.Matrix([[sp.diff(m,L),sp.diff(m,M)],
                                                  [sp.diff(n,L),sp.diff(n,M)]])))
    assert parameter_jacobian!=0
    old=[relation({(3,0):1,(0,3):1,(1,1):-1,(2,2):-1}),
         relation({(1,2):1,(2,1):1,(3,3):-1,(0,0):-K}),
         relation({(1,0):1,(0,1):a,(3,2):b}),
         relation({(2,3):1,(3,2):a,(0,1):K*b}),
         relation({(2,0):1,(0,2):d,(3,1):e}),
         relation({(1,3):1,(3,1):d,(0,2):K*e})]
    old_columns=sp.Matrix.hstack(*(flatten(matrix) for matrix in old))
    source_pivot_rows=[12,6,4,11,8,7]
    source_rank_minor=sp.factor(old_columns[source_pivot_rows,:].det())
    assert source_rank_minor==1
    # Old letters (u,x,y,t) in terms of Stafford's (v0,v1,v2,v3).
    change=sp.Matrix([[q/r,0,0,q*L/(p*r)],[0,1,p,0],[0,1,-p,0],[q,0,0,-q*L/p]])
    p_squared=-L/M
    q_squared=(1+L*M)/(M*(L+M))
    alpha,beta=-L*L,M*M
    gamma=(L*L-M*M)/(1-L*L*M*M)
    assert sp.factor(alpha+beta+gamma+alpha*beta*gamma)==0
    stafford=[relation({(0,1):1,(1,0):-1,(2,3):-alpha,(3,2):-alpha}),
              relation({(0,1):1,(1,0):1,(2,3):-1,(3,2):1}),
              relation({(0,2):1,(2,0):-1,(3,1):-beta,(1,3):-beta}),
              relation({(0,2):1,(2,0):1,(3,1):-1,(1,3):1}),
              relation({(0,0):-1,(1,1):1,(2,2):1,(3,3):1}),
              relation({(1,1):1,(2,2):(1+alpha)/(1-beta),(3,3):(1-alpha)/(1+gamma)})]
    target=sp.Matrix.hstack(*(flatten(matrix) for matrix in stafford))
    rows=list(target.T.rref()[1])
    assert len(rows)==6
    target_rank_minor=sp.factor(target[rows,:].det())
    assert target_rank_minor!=0
    inverse=target[rows,:].inv()
    moved=sp.Matrix.hstack(*(flatten(change.T*matrix*change) for matrix in old))
    residual=(moved-target*inverse*moved[rows,:]).applyfunc(sp.factor)
    def reduction(value):
        numerator=sp.together(value).as_numer_denom()[0]
        result=sp.rem(numerator,p*p-p_squared,p)
        result=sp.rem(result,q*q-q_squared,q)
        return sp.factor(result)
    failures=[(i,j,str(reduction(residual[i,j]))) for i in range(16) for j in range(6) if reduction(residual[i,j])!=0]
    assert not failures,failures
    determinant=sp.factor(change.det())
    assert determinant!=0
    result={'status':'PASS','standard_family':'Stafford S_infinity, four Sklyanin relations plus two central quadrics',
            'standard_parameters':{'alpha':str(alpha),'beta':str(beta),'gamma':str(gamma)},
            'normalization_r':str(r),'p_squared':str(p_squared),'q_squared':str(q_squared),
            'm':str(sp.factor(m)),'n':str(n),'basis_determinant':str(determinant),
            'rational_inverse':{'L':'(m+1)*(m+r)/(m*n)','M':'(m+1)*(m-r)/(m*n)'},
            'parameter_jacobian_m_n_over_L_M':str(parameter_jacobian),
            'source_relation_rank_minor':str(source_rank_minor),
            'target_relation_rank_minor':str(target_rank_minor),
            'transformed_relation_rank':6,
            'change_old_u_x_y_t_to_new_v0_v1_v2_v3':[[str(value) for value in change.row(i)] for i in range(4)],
            'scope':'Generic exact graded relation-space isomorphism after explicit quadratic field extensions. Boundary AS claims are separate.'}
    if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,separators=(',',':')))


if __name__=='__main__':main()
