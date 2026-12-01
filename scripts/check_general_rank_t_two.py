#!/usr/bin/env python3
"""General fixed-F rank(T)=2 reduction, exact over characteristic zero.

2026-12-02 / v1. Reproduction: python scripts/check_general_rank_t_two.py.
Proof: research/notes/finite_edge_completion_search.tex.
This does not claim existence of a finite or AS window.
No normalization of Xv,Yv to coordinate vectors is used.
"""
import sys
from pathlib import Path
import sympy as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'scripts'))
from check_finite_edge_completion_moment import SL3, commutator
from check_finite_edge_completion_search import fixed_input
from check_structured_rank_t_two import core_matrix, unknowns

F = fixed_input()
e1, e2, v = (sp.eye(3)[:, i] for i in range(3))


def zero(M):
    if not isinstance(M, sp.MatrixBase):
        return sp.cancel(M) == 0
    return all(sp.cancel(x) == 0 for x in M)


def reconstruction_plane(X, Y):
    S = sp.Matrix.hstack(v, X*v, Y*v)
    if S.det() == 0:
        raise ValueError('rank(T) must equal 2')
    Sinv = S.inv()
    basis = []
    for u in (e1, e2):
        H = sp.Matrix.hstack(u, X*u, Y*u) * Sinv
        basis.append(H - sp.trace(H)*sp.eye(3)/3)
    A, B = basis
    assert all(zero(commutator(Q,H)*v) for Q in (X,Y) for H in basis)
    assert zero(sp.Matrix.hstack(v,A*v,B*v).det()-1)
    return A, B


def reconstruct_G(X, Y, P):
    """G is unique after the first two rows of all commutators are imposed.

    This formula solves that subsystem if and only if the 4 at-v equations
    and 18 core conditions hold. It can be evaluated before checking them.
    """
    from check_fixed_edge_reconstruction import reconstruct
    T = [[commutator(Q,Pd) for Pd in P] for Q in (X,Y)]
    return reconstruct(T)


def residuals(G, Q, P):
    return sp.Matrix([commutator(G[a],F[c])[b,d]+commutator(Q[b],P[d])[a,c]
                      for a in range(3) for b in range(3)
                      for c in range(3) for d in range(3)])


def q3_affine(X, Y, P):
    """Return trace-zero Q3(z1,z2), imposing its 6 at-v equations.

    Requires P2,P3 independent in the reconstruction plane. Q3's remaining
    21 scalar equations still have to be checked; they are affine-linear
    in z1,z2 after P is fixed.
    """
    R = sp.Matrix.hstack(v,P[1]*v,P[2]*v)
    if R.det() == 0:
        raise ValueError('P2,P3 must be independent')
    z1,z2 = sp.symbols('z1 z2')
    Rinv = R.inv()
    k2 = -commutator(X,P[1])*e1
    k3 = -commutator(X,P[2])*e1/2
    Z0 = sp.Matrix.hstack(sp.zeros(3,1),k2,k3)*Rinv
    basis=[]
    for u in (e1,e2):
        H=sp.Matrix.hstack(u,P[1]*u,P[2]*u)*Rinv
        basis.append(H-sp.trace(H)*sp.eye(3)/3)
    Z = Z0-sp.trace(Z0)*sp.eye(3)/3+z1*basis[0]+z2*basis[1]
    assert sp.cancel(sp.trace(Z)) == 0
    assert zero(commutator(Z,P[1])*v-k2)
    assert zero(commutator(Z,P[2])*v-k3)
    return Z, (z1,z2)


def complete_pair(X, Y, coefficients):
    """For one exact P coefficient vector in ker(core), solve Q3 exactly."""
    A,B=reconstruction_plane(X,Y)
    M,Ps=core_matrix(X,Y,A,B)
    k=sp.Matrix(coefficients)
    if not zero(M*k):
        raise ValueError('P coefficients do not satisfy the core equations')
    P=tuple(H.subs(dict(zip(unknowns,k))) for H in Ps)
    G=reconstruct_G(X,Y,P)
    Z,zz=q3_affine(X,Y,P)
    equations=residuals(G,(X,Y,Z),P)
    system,rhs=sp.linear_eq_to_matrix(equations,zz)
    solution=sp.linsolve((system,rhs),zz)
    return G,P,Z,zz,solution


def remaining_seven(X,Y,Z,P):
    T={(b,d):commutator(Q,Pd) for b,Q in enumerate((X,Y)) for d,Pd in enumerate(P)}
    U=[commutator(Z,Pd) for Pd in P]
    return sp.Matrix.vstack(U[0]*e1-2*T[1,0]*e2,
                            U[0]*e2,
                            U[0]*v+(T[0,1]+T[1,2])*e2,
                            U[1]*e1-T[1,1]*e2-T[1,0]*e1,
                            U[1]*e2+T[1,0]*e2,
                            U[2]*e1,
                            U[2]*e2+T[1,1]*e2+T[1,0]*e1)


def check_extension():
    # An exact independent-P2,P3 boundary control. It is not Frobenius:
    # its G-triple has traceless centralizer dimension two.
    X=sp.Matrix([[1,0,1],[-4,-1,0],[0,0,0]])
    Y=sp.Matrix([[0,0,0],[-1,0,1],[0,0,0]])
    A,B=reconstruction_plane(X,Y)
    M,_=core_matrix(X,Y,A,B)
    G,P,Z,zz,solution=complete_pair(X,Y,M.nullspace()[0])
    assert solution==sp.FiniteSet(sp.Tuple(-1,4))
    Z=Z.subs(dict(zip(zz,next(iter(solution)))))
    assert zero(residuals(G,(X,Y,Z),P))
    assert zero(remaining_seven(X,Y,Z,P))
    assert G==(sp.zeros(3),2*F[1],sp.zeros(3))
    # A dense pair demonstrates that reconstruction never uses Xv=e1,Yv=e2.
    X=sp.Matrix([[1,2,3],[4,5,6],[7,8,-6]])
    Y=sp.Matrix([[2,-1,1],[3,4,-2],[5,6,-6]])
    A,B=reconstruction_plane(X,Y)
    assert X*v!=e1 and Y*v!=e2
    s,t,u,w=sp.symbols('s t u w')
    assert sp.factor(sp.Matrix.hstack(v,(s*A+t*B)*v,(u*A+w*B)*v).det())==s*w-t*u
    print('PASS: general rank(T)=2 plane, determinant identity, Q3 two-variable completion control.')


def check_dependent_triples():
    x,y,z=sp.symbols('x y z')
    w=sp.Matrix([x,y,z])
    B=sp.Matrix.hstack(*[sp.Matrix.vstack(*(commutator(H,J)*w for J in F)) for H in SL3])
    minor5=B.extract([r for r in range(9) if r!=5],range(8)).det()
    minor6=B.extract([r for r in range(9) if r!=6],range(8)).det()
    assert sp.factor(minor5)==3*x**5*y**3
    assert sp.factor(minor6)==-3*x**2*z**2*(2*x*z-y**2)**2
    H=y*sp.diag(1,1,-2)-3*z*sp.eye(3)[:,1]*sp.eye(3)[0,:]
    assert all(zero(commutator(H,J)*sp.Matrix([0,y,z])) for J in F)
    B0=B.subs(x,0)
    assert sp.factor(B0.extract([0,1,2,3,4,5,8],[0,1,2,3,4,5,6]).det())==-2*y**5*z**2
    assert B0.rank()==7
    point_bases=[
        (sp.eye(3)[:,0]*sp.eye(3)[1,:],sp.eye(3)[:,2]*sp.eye(3)[1,:],sp.diag(-1,2,-1)),
        (sp.eye(3)[:,0]*sp.eye(3)[2,:],sp.eye(3)[:,1]*sp.eye(3)[2,:],sp.diag(1,1,-2)),
        (sp.eye(3)[:,1]*sp.eye(3)[0,:],sp.eye(3)[:,2]*sp.eye(3)[0,:],sp.diag(2,-1,-1)),
    ]
    missing_coordinates=(1,2,0)
    for i,basis in enumerate(point_bases):
        wi=sp.eye(3)[:,i]
        assert B.subs(dict(zip((x,y,z),wi))).rank()==5
        assert all(zero(commutator(H,J)*wi) for H in basis for J in F)
        missing=missing_coordinates[i]
        assert all(H[missing,j]==0 for H in basis for j in range(3) if j!=missing)
    J=sp.Matrix([[0,0,1],[0,1,0],[1,0,0]])
    assert J*F[0].T*J==-F[0]
    assert J*F[1].T*J==F[1] and J*F[2].T*J==F[2]
    print('PASS: dependent P forces a common G-plane; dependent Q forces a common G-line.')


if __name__=='__main__':
    check_dependent_triples()
    check_extension()
