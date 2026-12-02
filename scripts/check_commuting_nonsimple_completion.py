#!/usr/bin/env python3
"""2026-12-02 / v1. Exact all-spectrum commuting cross elimination.

The 14-dimensional G-space is fixed in physical coordinates.  Centralizer
trace conditions give every solution to the 45 cross equations plus the
moment condition, including noncyclic A/B.  For individually cyclic A,B,
the companion note proves the universal dimension 15 or 16; the samples
here verify the implementation and polynomial identities, not that proof.
No finite-edge, irreducibility, Koszul, AS, or new-branch claim is made.
"""

from itertools import product
from pathlib import Path
import sys

import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_finite_edge_completion_moment import SL3, commutator, unit
from check_finite_edge_completion_search import fixed_input
from check_split_commuting_reduction import operator, coordinates

F = fixed_input()
V = s.eye(3)[:, 2]
E2 = s.eye(3)[:, 1]


def rank(M):
    return M.to_DM().to_field().rank()


def iszero(M):
    return all(s.cancel(x) == 0 for x in M)


def cyclic(M):
    return rank(s.Matrix.hstack(*(H.reshape(9, 1) for H in (s.eye(3), M, M*M)))) == 3


def fourteen_g():
    z = s.symbols('p1 p2 p3 t1 t2 t3 q2 q3 r2 s2 s3 u2 u3 w3')
    p1,p2,p3,t1,t2,t3,q2,q3,r2,s2,s3,u2,u3,w3 = z
    G = (
        s.Matrix([[p1,t2-p2,(u2-q2)/2],
                  [(u3-q3)/2,t1,-p2-2*t2],
                  [-p3-t3/2,(u3-q3)/2,-p1-t1]]),
        s.Matrix([[p2,q2,r2],[s2,t2,u2],[(u3+q3)/2,s2,-p2-t2]]),
        s.Matrix([[p3,q3,s2],[s3,t3,u3],[w3,s3,-p3-t3]]),
    )
    C = {(b,d): s.Matrix(3,3,lambda a,c: commutator(G[a],F[c])[b,d])
         for b,d in ((0,1),(2,1),(1,0),(1,2))}
    assert iszero(sum((commutator(G[a],F[a]) for a in range(3)),s.zeros(3)))
    assert all(commutator(G[a],F[c])[1,1] == 0 for a,c in product(range(3),repeat=2))
    assert all(s.trace(H) == 0 for H in C.values())
    inclusion = s.Matrix.vstack(*(coordinates(H) for H in G)).jacobian(z)
    assert rank(inclusion) == 14
    return G,C,z


def tracezero_centralizer(M):
    ad = s.Matrix.hstack(*(commutator(H,M).reshape(9,1) for H in SL3))
    basis = tuple(sum((coefficient*H for coefficient,H in zip(k,SL3)),s.zeros(3))
                  for k in ad.nullspace())
    assert len(basis) in (2,4)
    return ad,basis


def right_ad_particular(ad, target):
    """Solve [H,M]=target using an explicit nonzero maximal minor."""
    columns = ad.rref()[1]
    selected = ad[:,list(columns)]
    rows = selected.T.rref()[1]
    coefficients = selected[list(rows),:].inv()*target.reshape(9,1)[list(rows),:]
    H = sum((coefficients[i]*SL3[j] for i,j in enumerate(columns)),s.zeros(3))
    assert iszero(ad*coordinates(H)-target.reshape(9,1))
    return H


def commuting_stage(A,B):
    """All cross+moment solutions over any fixed exact rational base A,B."""
    assert s.trace(A) == s.trace(B) == 0 and commutator(A,B) == s.zeros(3)
    assert s.Matrix.hstack(V,A*V,B*V).det() != 0
    G,C,z = fourteen_g()
    adA,ZA = tracezero_centralizer(A)
    adB,ZB = tracezero_centralizer(B)
    # In the cyclic case E^0=<A,B>; this choice produces exactly 8 rows.
    testA = (A,B) if cyclic(A) else ZA
    testB = (A,B) if cyclic(B) else ZB
    constraints = [s.trace(H*C[key]) for key in ((0,1),(2,1)) for H in testB]
    constraints += [s.trace(H*C[key]) for key in ((1,0),(1,2)) for H in testA]
    M = s.Matrix(constraints).jacobian(z)
    assert M.shape == (2*(len(ZA)+len(ZB)),14)
    K = M.nullspace()
    gx = s.symbols(f'g0:{len(K)}')
    newz = sum((x*k for x,k in zip(gx,K)),s.zeros(14,1))
    substitution = dict(zip(z,newz))
    G = tuple(H.subs(substitution,simultaneous=True) for H in G)
    C = {key:H.subs(substitution,simultaneous=True) for key,H in C.items()}
    Q1 = right_ad_particular(adB,-C[0,1]); Q3 = right_ad_particular(adB,-C[2,1])
    P1 = right_ad_particular(adA,C[1,0]); P3 = right_ad_particular(adA,C[1,2])
    zz = s.symbols(f'z0:{2*(len(ZA)+len(ZB))}')
    matrices = [Q1,Q3,P1,P3]
    cursor = 0
    for i,Z in enumerate((ZB,ZB,ZA,ZA)):
        matrices[i] += sum((zz[cursor+j]*H for j,H in enumerate(Z)),s.zeros(3))
        cursor += len(Z)
    Q1,Q3,P1,P3 = matrices
    return G,(Q1,A,Q3),(P1,B,P3),gx+zz,M


def audit_case(name,A0,B0,v0,S):
    assert S.det() != 0 and S*v0 == V
    A = S*A0*S.inv(); B = S*B0*S.inv()
    G,Q,P,parameters,M = commuting_stage(A,B)
    vector = s.Matrix.vstack(*(coordinates(H) for H in (*G,Q[0],Q[2],P[0],P[2])))
    inclusion = vector.jacobian(parameters)
    original = operator(F,A,B)
    assert rank(inclusion) == len(parameters)
    assert iszero(original*inclusion)
    assert rank(original)+len(parameters) == 56
    assert len(parameters) == 14-rank(M)+M.rows
    if cyclic(A) and cyclic(B):
        exceptional = rank(s.Matrix.hstack(E2,A*E2,B*E2)) == 1
        assert rank(M) == 7-int(exceptional)
        assert len(parameters) == 15+int(exceptional)
    cross = []; corner = []
    for a,b,c,d in product(range(3),repeat=4):
        residual = s.expand(commutator(G[a],F[c])[b,d]+commutator(Q[b],P[d])[a,c])
        (cross if b==1 or d==1 else corner).append(residual)
    assert len(cross) == 45 and all(x == 0 for x in cross)
    assert len(corner) == 36
    assert all(s.Poly(x,*parameters).total_degree() <= 2 for x in corner)
    print(f'PASS {name}: trace matrix {M.rows}x14 rank {rank(M)}; '
          f'cross+moment dimension {len(parameters)}; all45 and residual36 exact.',flush=True)


def main():
    fourteen_g()
    print('PASS universal fourteen-variable G identity and full moment.',flush=True)
    generic = s.Matrix([[0,1,1],[0,0,1],[1,2,3]])
    jordan = unit(1,0)+unit(2,1)
    for name,S in [
        ('triple_Jordan_generic',generic),
        ('triple_Jordan_e2_socle',s.Matrix([[0,1,0],[0,0,1],[1,0,0]])),
    ]:
        audit_case(name,jordan,jordan+jordan*jordan,s.eye(3)[:,0],S)
    H=s.diag(-2,1,1);J=unit(2,1);v0=s.Matrix([1,1,0])
    for name,S in [
        ('double_Jordan_generic',s.Matrix([[1,-1,2],[2,-2,1],[1,0,3]])),
        ('double_Jordan_e2_eigen',s.Matrix([[0,0,1],[1,-1,0],[0,1,0]])),
    ]:
        audit_case(name,H+J,2*H+3*J,v0,S)
    companion=s.Matrix([[0,0,1],[1,0,1],[0,1,0]])
    audit_case('irreducible_rational_cubic',companion,
               companion**2-s.trace(companion**2)*s.eye(3)/3,s.eye(3)[:,0],generic)
    splitS=s.Matrix([[1,2,-3],[2,-3,1],[1,1,-1]])
    audit_case('semisimple',s.diag(-1,0,1),s.diag(1,2,-3),s.ones(3,1),splitS)
    audit_case('semisimple_one_noncyclic',s.diag(1,1,-2),s.diag(-1,0,1),s.ones(3,1),splitS)
    audit_case('semisimple_both_noncyclic',s.diag(1,1,-2),s.diag(1,-2,1),s.ones(3,1),splitS)
    audit_case('triple_Jordan_one_noncyclic',jordan*jordan,jordan,s.eye(3)[:,0],generic)
    audit_case('square_zero_jointly_cyclic',unit(1,0),unit(2,0),s.eye(3)[:,0],generic)
    print('All computations are over QQ.  No finite-edge or AS assertion.',flush=True)


if __name__ == '__main__':
    main()
