#!/usr/bin/env python3
"""2026-12-02 / v1. Two physical charts for the noncommuting central pair.

The full-completion obstruction below is an exact sequence of rational
polynomial identities, not a numerical search or a Groebner assertion.
It excludes one specified central base, not the whole noncommuting branch.
The open rank-42/rank-44 statements concern only the linear stage.
"""
from itertools import combinations, product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as s
from check_finite_edge_completion_moment import SL3, commutator, unit
from check_split_commuting_reduction import CROSS, F0, operator

v = s.eye(3)[:, 2]
CORNERS = tuple((a,b,c,d) for a,b,c,d in product(range(3),repeat=4)
                if b != 1 and d != 1)
FREE = (9,25,30,31,35,38,39,46,47,49,51,53,54,55)
MINOR_ROWS = (0,1,2,3,5,6,7,8,9,11,12,13,14,15,16,17,18,20,21,22,
              23,24,26,27,28,29,30,31,32,33,35,36,37,38,39,41,42,43,
              44,45,47,51)
MINOR_COLS = tuple(i for i in range(56) if i not in FREE)


def zero(M):
    return all(s.cancel(x) == 0 for x in M)


def exact_rank(M):
    return len(M.to_DM().to_field().rref()[1])


def central_pair(t,a,b,c,d,p,q,mu,nu,z,swap=False):
    """d*z*kappa != 0 is the chart domain; S is a physical coordinate change."""
    t,a,b,c,d,p,q,mu,nu,z = map(s.sympify,(t,a,b,c,d,p,q,mu,nu,z))
    S = s.Matrix([[1,0,0],[0,0,1],[t,1,0]])
    A = s.Matrix([[a,p,q],[0,b,c],[0,d,-a-b]])
    h = ((a-b)*z+3*nu*p)/d
    B = s.Matrix([[mu*a-2*nu,mu*p+z,mu*q+h],
                  [0,mu*b+nu,mu*c],[0,mu*d,-mu*(a+b)+nu]])
    kappa = (((2*a+b)*(a-b)-c*d)*z
             +3*nu*((2*a+b)*p+d*q))/d
    A,B = S*A*S.inv(),S*B*S.inv()
    return ((B,A) if swap else (A,B)), s.factor(kappa)


def recover_pair(A,B):
    """Inverse on the union of the two charts; no similarity gauge is discarded."""
    C = commutator(A,B)
    assert s.cancel(s.trace(A)) == s.cancel(s.trace(B)) == 0
    assert zero(C[:,0]) and zero(C[:,2]) and C[0,1] != 0
    assert s.Matrix.hstack(v,A*v,B*v).det() != 0
    t = C[2,1]/C[0,1]
    S = s.Matrix([[1,0,0],[0,0,1],[t,1,0]])
    X,Y = S.inv()*A*S,S.inv()*B*S
    swap = X[2,1] == 0
    if swap: X,Y = Y,X
    a,b,c,d,p,q = X[0,0],X[1,1],X[1,2],X[2,1],X[0,1],X[0,2]
    assert d != 0
    mu = Y[2,1]/d
    nu = Y[1,1]-mu*b
    z = Y[0,1]-mu*p
    pars = t,a,b,c,d,p,q,mu,nu,z
    (AA,BB),kappa = central_pair(*pars,swap=swap)
    assert z != 0 and kappa != 0 and zero(AA-A) and zero(BB-B)
    return pars,swap


def linear_system(A,B,rank_one_columns=False):
    C = commutator(A,B)
    M = operator(F0,A,B)
    rhs = s.Matrix([-C[a,c] if b == d == 1 else 0
                    for a,b,c,d in CROSS]+[0]*9)
    if rank_one_columns:
        for block,T in ((3,A),(6,B)):
            row = s.Matrix([[s.det(s.Matrix.hstack(v,T*v,H*v))
                             if i == block else 0
                             for i in range(7) for H in SL3]])
            M = M.col_join(row)
        rhs = rhs.col_join(s.zeros(2,1))
    return M,rhs


def affine_stage(A,B,rank_one_columns=False):
    M,rhs = linear_system(A,B,rank_one_columns)
    rr,pivots = M.row_join(rhs).rref()
    if 56 in pivots:
        return None
    free = tuple(i for i in range(56) if i not in pivots)
    variables = s.symbols(f'x0:{len(free)}')
    x = s.zeros(56,1)
    for j,f in enumerate(free): x[f] = variables[j]
    for row,col in enumerate(pivots):
        x[col] = rr[row,56]-sum(rr[row,f]*x[f] for f in free)
    assert zero(M*x-rhs)
    matrices = tuple(sum((x[8*i+j]*SL3[j] for j in range(8)),s.zeros(3))
                     for i in range(7))
    G = matrices[:3]
    Q = matrices[3],A,matrices[4]
    P = matrices[5],B,matrices[6]
    return G,Q,P,variables,free


def residuals(G,Q,P,indices=CORNERS):
    return [s.expand(commutator(G[a],F0[c])[b,d]
                     +commutator(Q[b],P[d])[a,c])
            for a,b,c,d in indices]


def constant_span_certificate(equations,targets,variables):
    """Return and verify rational witnesses expressing targets as linear combinations."""
    pp = [s.Poly(e,*variables) for e in equations]
    tt = [s.Poly(e,*variables) for e in targets]
    monomials = sorted({m for p in pp+tt for m in p.monoms()})
    matrix = s.Matrix([[p.coeff_monomial(m) for p in pp] for m in monomials])
    target = s.Matrix([[p.coeff_monomial(m) for p in tt] for m in monomials])
    coeff,free = matrix.gauss_jordan_solve(target)
    coeff = coeff.subs({z:0 for z in free})
    assert not coeff.free_symbols and matrix*coeff == target
    for j,t in enumerate(targets):
        assert s.expand(t-sum(coeff[i,j]*equations[i]
                              for i in range(len(equations)))) == 0
    return coeff


def check_charts():
    pars = s.symbols('t a b c d p q mu nu z')
    (A,B),kappa = central_pair(*pars)
    t,a,b,c,d,p,q,mu,nu,z = pars
    u = s.Matrix([1,0,t])
    assert zero(commutator(A,B)-kappa*u*s.Matrix([[0,1,0]]))
    assert s.factor(s.Matrix.hstack(v,A*v,B*v).det()) == -d*z
    assert zero(A*u-a*u) and zero(B*u-(mu*a-2*nu)*u)
    assert s.cancel(s.trace(A)) == s.cancel(s.trace(B)) == 0
    cases = [(0,0,1,0,1,1,0,1,1,1),
             (2,1,2,3,-1,2,3,0,2,1),
             (-3,0,0,0,1,2,1,2,1,3),
             (1,1,2,0,3,1,1,0,0,1)]
    for values in cases:
        for swap in (False,True):
            (AA,BB),kk = central_pair(*values,swap=swap)
            assert kk != 0
            recover_pair(AA,BB)
    # The mu=0 swapped control requires the second chart: this is not a
    # redundant reordering of a solution in the first chart.
    (AA,BB),_ = central_pair(*cases[1],swap=True)
    assert recover_pair(AA,BB)[1]
    print('PASS universal two-chart commutator, determinant and eigenline identities; inverse controls.')


def check_linear_stage():
    (A,B),_ = central_pair(0,0,1,0,1,1,0,1,1,1)
    assert A == s.Matrix([[0,0,1],[0,-1,1],[0,0,1]])
    assert B == s.Matrix([[-2,2,2],[0,0,1],[0,0,2]])
    assert commutator(A,B) == 2*unit(0,1)
    M,rhs = linear_system(A,B)
    assert M.shape == (54,56)
    assert M[list(MINOR_ROWS),list(MINOR_COLS)].det(method='domain-ge') == 110592
    assert exact_rank(M) == exact_rank(M.row_join(rhs)) == 42
    N,nn = linear_system(A,B,True)
    assert exact_rank(N) == exact_rank(N.row_join(nn)) == 44
    G,Q,P,variables,free = affine_stage(A,B)
    assert free == FREE and len(variables) == 14
    assert zero(sum((commutator(G[i],F0[i]) for i in range(3)),s.zeros(3)))
    assert all(e == 0 for e in residuals(G,Q,P,CROSS))
    eq = residuals(G,Q,P)
    assert len(eq) == 36 and all(s.Poly(e,*variables).total_degree() <= 2 for e in eq)
    for b,d in product((0,2),repeat=2):
        assert s.expand(sum(eq[CORNERS.index((a,b,a,d))] for a in range(3))) == 0
    # Independent rank-10 check for the G-only central and partial-trace constraints.
    columns=[]
    for a,H in product(range(3),SL3):
        difference = s.zeros(3,1);difference[a]=H[1,0]-H[2,1]
        columns.append(difference.col_join(commutator(H,F0[a]).reshape(9,1)))
    central_moment = s.Matrix.hstack(*columns)
    assert exact_rank(central_moment) == 10
    assert central_moment[[0,1,2,3,4,5,6,8,9,10],
                          [0,1,2,3,4,5,10,12,13,18]].det() == -8
    G1,Q1,P1,x1,_ = affine_stage(A,B,True)
    assert len(x1) == 12
    for H,T,U in ((Q1[0],A,B),(P1[2],B,A)):
        coefficients = s.Matrix.hstack(T*v,v).gauss_jordan_solve(H*v)[0]
        defect = H-coefficients[0]*T-coefficients[1]*s.eye(3)
        assert zero(defect*v) and zero(defect*U*v)
        for ii,jj in product(combinations(range(3),2),repeat=2):
            assert s.expand(defect[list(ii),list(jj)].det()) == 0
    print('PASS rank-42 minor = 110592; rank-one-column stage rank44; dimensions14/12 at the stated base.')
    print('PASS all45 physical equations, partial trace, and the four corner trace redundancies.')
    return G,Q,P,variables,eq


def check_rational_base_obstruction(G,Q,P,x,eq):
    # Each first-round relation is a rational constant combination of the
    # original36 corner equations. Each second-round relation is such a
    # combination after the first simultaneous substitution. No GB is used.
    first = {
        x[1]:x[12]/16+x[13]/16+x[2]/2-x[3]
             +11*(x[7]+x[8])/192+x[9]/8-s.Rational(83,192),
        x[10]:x[12]/2-x[13]+(x[7]+x[8])/6+s.Rational(1,3),
        x[11]:2*(x[7]+x[8])/3+s.Rational(4,3),
        x[4]:-3*x[6]/2+5*(x[7]+x[8])/12+s.Rational(103,12),
        x[5]:-x[6]+(x[7]+x[8])/2+s.Rational(23,2),
    }
    constant_span_certificate(eq,[k-f for k,f in first.items()],x)
    after1=[s.expand(e.subs(first,simultaneous=True)) for e in eq]
    active1=tuple(z for z in x if z not in first)
    second={x[0]:-2,x[12]:s.Rational(15,4),x[13]:-s.Rational(3,4),
            x[2]:-x[3]-s.Rational(1,2),x[7]:-x[8]-11,x[9]:s.Rational(9,2)}
    constant_span_certificate(after1,[k-f for k,f in second.items()],active1)
    final={k:s.expand(f.subs(second,simultaneous=True)) for k,f in first.items()}
    final.update(second)
    residual=s.expand(eq[CORNERS.index((0,0,0,0))].subs(final,simultaneous=True))
    assert residual == -s.Rational(21,2)
    print('PASS exact polynomial consequence chain: 5 then6 affine relations force E1111=-21/2.')
    print('The specified rational central pair has no full completion over any characteristic-zero field.')


def main():
    check_charts()
    G,Q,P,x,eq = check_linear_stage()
    check_rational_base_obstruction(G,Q,P,x,eq)


if __name__ == '__main__':
    main()
