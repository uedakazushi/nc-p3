#!/usr/bin/env python3
"""Exact Grassmann chart and proper determinantal support of the neutral base.

All coefficients are public universal frame coordinates. This verifies rational
coordinate identities and one Q-rank witness, not an AS or component-count test.
"""

from itertools import combinations, product
import json

import sympy as sp
from sympy.polys.matrices import DomainMatrix

FREE = (5, 7, 8, 9, 11, 16, 28, 29, 37)
NEUTRAL = (0, 1, 3, 5, 6, 7, 8, 9, 11, 13, 14, 16, 17, 20, 21, 28, 29, 30, 37)


def neutral_base(z):
    return sp.Matrix([
        [0,0,0,z[0],z[1],z[3],z[5],0,z[6]],
        [0,0,z[7],z[8],z[9],z[11],0,0,0],
        [0,-z[7],0,z[13],z[14],0,z[16],0,z[17]],
        [-z[0],-z[8],-z[13],0,0,0,0,z[20],z[21]],
        [-z[1],-z[9],-z[14],0,0,0,0,0,0],
        [-z[3],-z[11],0,0,0,0,z[28],z[29],z[30]],
        [-z[5],0,-z[16],0,0,-z[28],0,z[37],0],
        [0,0,0,-z[20],0,-z[29],-z[37],0,0],
        [-z[6],0,-z[17],-z[21],0,-z[30],0,0,0],
    ])


def inverse_coordinates(z, t):
    delta = z[7]*z[28]-z[11]*z[16]
    out = {}
    out[z[17]] = z[16]*t[3,4]/z[37]-z[7]*t[2,4]/z[9]
    out[z[30]] = z[28]*t[3,4]/z[37]-z[11]*t[2,4]/z[9]
    out[z[14]] = (delta*t[2,3]-z[16]*z[29]*z[9])/(z[11]*z[37])
    out[z[13]] = (delta*t[1,2]/z[28]+out[z[14]]*z[8])/z[9]
    out[z[3]] = (delta*t[0,3]/z[7]+z[29]*z[5])/z[37]
    out[z[0]] = t[0,1]-(z[11]*out[z[13]]*z[5]+z[16]*out[z[3]]*z[8])/delta
    out[z[1]] = t[0,2]-(z[11]*out[z[14]]*z[5]+z[16]*out[z[3]]*z[9])/delta
    out[z[6]] = t[0,4]+z[5]*t[3,4]/z[37]
    out[z[20]] = t[1,3]-(z[11]*out[z[13]]*z[37]+z[16]*z[29]*z[8])/delta
    out[z[21]] = t[1,4]-z[8]*t[2,4]/z[9]
    return {v: sp.factor(f) for v,f in out.items()}


def frame_blocks(z):
    words = list(product(range(4), repeat=4))
    index = {w:j for j,w in enumerate(words)}
    pi = (1,0,3,2)
    tensor = sp.zeros(256,1)
    count = 0
    for w in words:
        rotated = w[2:]+w[:2]
        if w < rotated and w[0]!=w[1] and w[2]!=w[3] and w[2]!=pi[w[1]] and w[0]!=pi[w[3]]:
            tensor[index[w]],tensor[index[rotated]] = z[count],-z[count]
            count += 1
    assert count == 38
    first = tensor.reshape(16,16)
    second = tensor[[index[(w[3],w[0],w[1],w[2])] for w in words],:].reshape(16,16)
    a,c = (7,9,11),(0,3,8)
    b = [j for j in range(16) if j//4!=j%4 and j not in a]
    d = [j for j in range(16) if j%4!=pi[j//4] and j not in c]
    assert first.extract(b,b) == neutral_base(z)
    return first.extract(a,b),second.extract(c,d),second.extract(d,d)


def linear_matrix(z, x, blocks):
    B,D,C = blocks
    U = neutral_base(z).subs(x)
    KU = sp.Matrix.hstack(*U.nullspace())
    KD = sp.Matrix.hstack(*D.subs(x).nullspace())
    assert KU.shape == (9,3) and KD.shape == (9,6)
    ys = [z[j] for j in range(38) if j not in NEUTRAL]
    entries = list(B*KU)
    second = KD.T*C*KD
    entries += [second[a,b] for a,b in combinations(range(6),2)]
    L,constant = sp.linear_eq_to_matrix(entries,ys)
    assert constant == sp.zeros(24,1)
    return L, KU, ys


def certificate():
    z = sp.symbols('z:38')
    U = neutral_base(z)
    J,R = (1,2,5,6),(0,3,4,7,8)
    A = U.extract(J,J)
    delta = z[7]*z[28]-z[11]*z[16]
    assert sp.expand(A.det()-delta**2) == 0
    S = (U.extract(R,R)+U.extract(J,R).T*A.inv()*U.extract(J,R)).applyfunc(sp.factor)
    t = {(a,b):sp.Symbol(f't{a}{b}') for a,b in combinations(range(5),2)}
    inverse = inverse_coordinates(z,t)
    back = {v:S[a,b] for (a,b),v in t.items()}
    assert all(sp.cancel(S[a,b].subs(inverse,simultaneous=True)-v)==0 for (a,b),v in t.items())
    assert all(sp.cancel(f.subs(back,simultaneous=True)-v)==0 for v,f in inverse.items())
    assert all(f.free_symbols <= set(t.values())|{z[j] for j in FREE} for f in inverse.values())
    blocks = frame_blocks(z)

    # A single exact rational point proves that the determinantal support is
    # proper. The two vectors give a rank2 Pluecker matrix over Q.
    free_values = (50,54,6,34,66,63,52,39,62)
    vectors = ((45,74,27,64,17),(36,17,96,12,79))
    values = {z[j]:sp.Integer(v) for j,v in zip(FREE,free_values)}
    values.update({t[a,b]:sp.Integer(vectors[0][a]*vectors[1][b]-vectors[0][b]*vectors[1][a]) for a,b in t})
    assert (z[7]*z[11]*z[28]*z[9]*z[37]*delta).subs(values) != 0
    x = {**{z[j]:values[z[j]] for j in FREE},**{v:f.subs(values) for v,f in inverse.items()}}
    assert U.subs(x).rank() == 6
    L,_,_ = linear_matrix(z,x,blocks)
    rank = len(DomainMatrix.from_Matrix(L).convert_to(sp.QQ).rref()[1])
    assert rank == 19
    # Entire rank-six fiber over the fixed quantum neutral coordinates.
    q = dict.fromkeys((z[j] for j in NEUTRAL),sp.S.Zero)
    q.update({z[j]:v for j,v in zip((6,7,9,11,16,21,28,37),
        (4,2-2*sp.I,-2-2*sp.I,-4*sp.I,-4*sp.I,4,-2-2*sp.I,-2+2*sp.I))})
    assert sp.expand(delta.subs(q)) == 8
    assert S.subs(q).applyfunc(sp.expand) == sp.Matrix([
        [0,0,0,0,4],[0,0,0,0,4],[0,0,0,0,0],[0,0,0,0,0],[-4,-4,0,0,0]])
    Lq,_,ys = linear_matrix(z,q,blocks)
    assert len(DomainMatrix.from_Matrix(Lq.applyfunc(sp.expand)).convert_to(sp.QQ_I).rref()[1]) == 14
    r0,r1,r2,r3,r4 = sp.symbols('r:5')
    y = dict(zip(ys,[0,(1-sp.I)*r1,-sp.I*r0,(1-sp.I)*(r2+sp.I*r3)/2,
        r1,0,(1-sp.I)*r1,sp.I*r1,-(1+sp.I)*r1,0,-(1+sp.I)*r1,
        (1-sp.I)*(-sp.I*r2-r3)/2,-sp.I*r1,r0,r1,r2,r3,0,r4]))
    assert (Lq*sp.Matrix([y[v] for v in ys])).applyfunc(sp.expand) == sp.zeros(24,1)
    assert sp.Matrix([y[v] for v in ys]).jacobian((r0,r1,r2,r3,r4)).rank() == 5
    chosen = (0,1,2,4,6,8)
    Aq = U.subs(q).extract(chosen,chosen)
    BA = blocks[0].subs(y).extract(range(3),chosen)
    quadrics = (BA*Aq.inv()*BA.T).applyfunc(sp.expand)
    assert quadrics == sp.Matrix([[0,sp.I*r0*r1,0],[-sp.I*r0*r1,0,0],[0,0,0]])
    assert y[z[4]]*y[z[32]] == (1-sp.I)*r1**2
    # Physical parity-diagonal contraction of the whole quantum-base fiber.
    pi = (1,0,3,2)
    representatives = [w for w in product(range(4),repeat=4)
        if w<w[2:]+w[:2] and w[0]!=w[1] and w[2]!=w[3]
        and w[2]!=pi[w[1]] and w[0]!=pi[w[3]]]
    even,odd = (-1,-1,0,0),(0,0,1,1)
    weights = [even[a]+odd[b]+even[c]+odd[d] for a,b,c,d in representatives]
    assert all(weights[j]==0 for j in NEUTRAL if q[z[j]]!=0)
    parameter_weights = {r1:0,r2:1,r3:1,r4:2}
    for variable,polynomial in y.items():
        polynomial = sp.expand(sp.sympify(polynomial).subs(r0,0))
        if polynomial:
            assert all(parameter_weights[v]==weights[z.index(variable)] for v in polynomial.free_symbols)
    return {
        'status':'PASS', 'field':'Q; quantum fiber over Q(i)',
        'pivot_four_indices':J, 'remaining_five_indices':R,
        'invertible_product':'z7*z11*z28*z9*z37*(z7*z28-z11*z16)',
        'free_coordinate_indices':FREE,
        'both_rational_inverse_compositions_zero':True,
        'grassmann_base_dimension':16,
        'linear_map_shape':list(L.shape), 'exact_witness_linear_rank':rank,
        'witness_free_coordinates':free_values, 'witness_pluecker_vectors':vectors,
        'quantum_linear_kernel_dimension':5,
        'quantum_fiber_quadrics':['i*r0*r1','0','0'],
        'quantum_fiber_nonzero_condition':'r1 != 0',
        'quantum_fiber_scheme':'A^3 x G_m',
        'physical_contraction_parameter_weights':[0,1,1,2],
        'scope':'Exact identities and a full-rank rational witness. Smoothness/irreducibility use the separate Grassmann proof. No full-frame component decomposition or AS assertion.',
    }


if __name__ == '__main__':
    print(json.dumps(certificate(),indent=2))
