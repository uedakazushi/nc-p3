#!/usr/bin/env python3
"""Uniform opposite-kernel obstruction to membership in the quadric cone component QC for W_theta.

All calculations are in K[theta], K=Q[a]/(a^4+1).  Opposite flattening has
rank14 and its kernel pencil contains a matrix of rank3 for every theta.
The 191-rank tangent certificate uses only nonzero K-pivots, so no special
value of theta is removed.  Geometric closed-incidence reasoning is in TeX.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
import sympy as sp
from verify_ore_resonant_double_pair import compact_formula, PARAMETERS, A_ROOT
from verify_ore_two_unit_face_layer import cyclic

a=A_ROOT
theta=sp.Symbol('theta')
AXES=range(4)
WORDS=tuple(product(AXES,repeat=4))
PAIRS=tuple(product(AXES,repeat=2))
PIVOT=tuple(i for i,(u,v) in enumerate(PAIRS) if u<v)
EXTRA=tuple(i for i in range(16) if i not in PIVOT)
RANKS={-4:1,-3:8,-2:23,-1:40,0:47,1:40,2:23,3:8,4:1}
MINOR_ROWS=[7,11,13,14,15,5,8,10,1,12,2,3,4,6]
MINOR_COLS=[8,1,2,4,3,10,13,5,14,6,7,15,11,12]


def mixed_tensor():
    p,q,A,B,C,X,Y,Z=PARAMETERS
    specialization={p:theta-a/2,q:sp.Rational(1,2),A:0,B:0,C:1,X:0,Y:1,Z:0}
    return {w:sp.expand(c.subs(specialization)) for w,c in compact_formula('B').items()
            if c.subs(specialization)!=0}


@lru_cache(maxsize=50000)
def reduce_k(z):
    z=sp.sympify(z)
    if not z or z.is_Rational:return z
    num,den=sp.fraction(sp.cancel(z))
    assert not den.has(theta)
    num=sp.rem(num,a**4+1,a)
    den=sp.rem(den,a**4+1,a)
    assert den!=0
    return sp.expand(sp.rem(num*sp.invert(den,a**4+1,a),a**4+1,a))


def opposite_matrix(tensor):
    return sp.Matrix([[tensor.get((i,k,j,l),0) for k,l in PAIRS] for i,j in PAIRS]).applyfunc(reduce_k)


def verify_opposite_kernel():
    M=opposite_matrix(mixed_tensor())
    first=sp.zeros(4);first[0,0]=1
    second=sp.zeros(4)
    second[0,3]=second[3,0]=a/2-theta
    second[1,2]=second[2,1]=1
    for basis in (first,second):
        assert all(reduce_k(v)==0 for v in M*sp.Matrix(16,1,list(basis)))
    # A fixed minor, whose value is a unit of K, gives rank>=14 for every theta.
    assert reduce_k(M.extract(MINOR_ROWS,MINOR_COLS).det(method='domain-ge'))==-64*a**2
    s,t=sp.symbols('s t')
    pencil=s*first+t*second
    assert sp.expand(pencil.extract([0,1,2],[0,1,2]).det())==-s*t**2
    # All generating Ore tensors have at most one x and one y in every word.
    ore_words=[(0,1,2,3),(0,1,3,2),(0,2,1,3),(0,2,3,1),
               (0,3,1,2),(0,3,2,1),(0,0,0,3),(0,3,3,3),(0,3,0,3)]
    for word in ore_words:
        generator=cyclic(word)
        assert all(w.count(1)<=1 and w.count(2)<=1 for w in generator)
        matrix=opposite_matrix(generator)
        assert matrix[:,5]==sp.zeros(16,1) and matrix[:,10]==sp.zeros(16,1)
    for word in ore_words[:6]:
        matrix=opposite_matrix(cyclic(word))
        assert all(matrix[:,5*j]==sp.zeros(16,1) for j in range(4))
    print('PASS: opposite rank14, two exact kernel generators, fixed minor -64*a^2, universal rank3 pencil witness; Ore kernel plane and quantum rank<=12 support certificates.')


def tangent_blocks():
    tensor=mixed_tensor();blocks=defaultdict(list);rows=defaultdict(list)
    for k,w in enumerate(WORDS):blocks[w.count(1)-w.count(2)].append(k)
    for side in (0,1):
        order=[w[side:]+w[:side] for w in WORDS]
        coefficients=dict(zip(order,[tensor.get(w,0) for w in WORDS]))
        M=sp.Matrix([[coefficients[left+right] for right in PAIRS] for left in PAIRS])
        core=M.extract(PIVOT,PIVOT)
        assert reduce_k(core.det())==1
        inverse=core.inv().applyfunc(reduce_k);select=sp.eye(16)
        assert all(reduce_k(v)==0 for v in M.extract(EXTRA,EXTRA)-M.extract(EXTRA,PIVOT)*inverse*M.extract(PIVOT,EXTRA))
        left=(select[list(EXTRA),:]-M.extract(EXTRA,PIVOT)*inverse*select[list(PIVOT),:]).applyfunc(reduce_k)
        right=(select[:,list(EXTRA)]-select[:,list(PIVOT)]*inverse*M.extract(PIVOT,EXTRA)).applyfunc(reduce_k)
        for i,j in product(range(10),repeat=2):
            word=PAIRS[EXTRA[i]]+PAIRS[EXTRA[j]]
            weight=word.count(1)-word.count(2)
            row=[reduce_k(left[i,4*u+v]*right[4*r+s,j])
                 for k in blocks[weight] for u,v,r,s in [order[k]]]
            # Each column has the same x/y character as its nonzero equation.
            for k,ordered_word in enumerate(order):
                if k in blocks[weight]:continue
                u,v,r,s=ordered_word
                assert reduce_k(left[i,4*u+v]*right[4*r+s,j])==0
            if any(row):rows[weight].append(row)
    return blocks,rows


def k_unit_rank(matrix):
    values=[[reduce_k(z) for z in row] for row in matrix.tolist()]
    rank=0
    while values and values[0]:
        choices=[(sp.count_ops(z),i,j,z) for i,row in enumerate(values)
                 for j,z in enumerate(row) if z and not z.has(theta)]
        if not choices:break
        _,i,j,pivot=min(choices,key=lambda z:z[:3])
        inverse=reduce_k(1/pivot)
        assert reduce_k(pivot*inverse)==1
        rank+=1
        values[0],values[i]=values[i],values[0]
        for row in values:row[0],row[j]=row[j],row[0]
        values=[[reduce_k(values[i][j]-values[i][0]*values[0][j]*inverse)
                 for j in range(1,len(values[0]))] for i in range(1,len(values))]
    assert not any(z for row in values for z in row)
    return rank


def verify_tangent():
    blocks,rows=tangent_blocks();total=0
    for weight,indices in sorted(blocks.items()):
        rank=k_unit_rank(sp.Matrix(rows[weight]))
        assert rank==RANKS[weight]
        total+=rank
        print('x/y weight',weight,'variables',len(indices),'rank',rank)
    assert total==191
    print('PASS: 191 constant-field unit pivots; affine tangent65, projective tangent64 for every theta, with no parameter jump.')


if __name__=='__main__':
    verify_opposite_kernel()
    verify_tangent()
