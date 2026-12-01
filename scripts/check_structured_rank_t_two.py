#!/usr/bin/env python3
"""Exact necessary-condition certificates for two fixed-F rank(T)=2 ansatzes.

2026-12-02 / v5. These checks exclude specified families; they do not
exclude every Q or construct a finite Frobenius or AS window. Reuses the
fixed input and matrix helpers from the existing completion checkers.

    python scripts/check_structured_rank_t_two.py
"""

from itertools import product

import sympy as sp

from check_finite_edge_completion_moment import SL3, commutator, unit
from check_finite_edge_completion_search import fixed_input

F = fixed_input()
e1, e2, v = (sp.eye(3)[:, i] for i in range(3))
unknowns = sp.symbols('p0:8') + sp.symbols('s t u w')


def zero(M):
    return all(sp.cancel(x) == 0 for x in M)


def core_vectors(T):
    """Six vector equations, involving only Q1,Q2 and P1,P2,P3."""
    return [T[1, 1] * e1,
            T[0, 2] * e2 - T[0, 1] * e1 + T[1, 2] * e1,
            T[0, 0] * e1,
            T[0, 0] * e2 - T[1, 0] * e1,
            2 * T[0, 0] * v - T[0, 2] * e1,
            T[1, 0] * v - T[1, 2] * e1]


def core_matrix(X, Y, A, B):
    P1 = sum((p * H for p, H in zip(unknowns[:8], SL3)), sp.zeros(3))
    s, t, u, w = unknowns[8:]
    Ps = (P1, s * A + t * B, u * A + w * B)
    T = {(b, d): commutator(Q, P)
         for b, Q in enumerate((X, Y)) for d, P in enumerate(Ps)}
    expressions = [x for V in core_vectors(T) for x in V]
    M, rhs = sp.linear_eq_to_matrix(expressions, unknowns)
    assert M.shape == (18, 12) and zero(rhs)
    return M, Ps


def check_core_is_necessary():
    T = {(b, d): sp.Matrix(3, 3, sp.symbols(f't{b}{d}_0:9'))
         for b, d in product(range(2), range(3))}
    G = [sp.Matrix(3, 3, sp.symbols(f'g{a}_0:9')) for a in range(3)]

    def residual(b, c, d):
        return sp.Matrix([commutator(G[a], F[c])[b, d] + T[b, d][a, c]
                          for a in range(3)])

    combinations = [residual(1, 0, 1),
                    residual(0, 1, 2) - residual(0, 0, 1) + residual(1, 0, 2),
                    residual(0, 0, 0),
                    residual(0, 1, 0) - residual(1, 0, 0),
                    2 * residual(0, 2, 0) - residual(0, 0, 2),
                    residual(1, 2, 0) - residual(1, 0, 2)]
    assert all(zero(A - B) for A, B in zip(core_vectors(T), combinations))
    print('PASS: all 18 core conditions are fixed linear combinations of the 81 residuals.')


def check_commuting_at_v_obstruction():
    a, b, c, d, e, f, g = sp.symbols('a b c d e f g')
    X = sp.Matrix([[a, d, 1], [b, -a, 0], [c, e, 0]])
    Y = sp.Matrix([[d, f, 0], [-a, -d, 1], [e, g, 0]])
    C = commutator(X, Y)
    assert X * v == e1 and Y * v == e2 and zero(C * v)
    assert sp.Matrix.hstack(v, X * v, X**2 * v).det() == b
    assert sp.factor(sp.Matrix.vstack(e2.T, e2.T * X, e2.T * X**2).det()) == -b**2
    assert zero((C * X + X * C) * e1)
    D = X**2 - sp.trace(X**2) * sp.eye(3) / 3
    T = {(i, j): commutator(Q, P)
         for i, Q in enumerate((X, Y)) for j, P in enumerate((-D, Y, -X))}
    assert all(zero(V) for V in core_vectors(T))
    Z = sp.Matrix(3, 3, sp.symbols('z0:9'))
    T31, T33 = commutator(Z, -D), commutator(Z, -X)
    assert zero(T31 - T33 * X - X * T33)
    print('PASS: symbolic identities supporting K=0 for Xv=e1,Yv=e2,Cv=0, '
          'rank(C)=2 and v cyclic for X. The stated rank hypotheses are required.')


def check_lower_commutator_rank_controls():
    """Small symbolic controls for the rank-one and zero proof cases."""
    r = sp.symbols('r')
    X0 = sp.diag(-1, 0, 1)
    Y0 = sp.Matrix([[r, -1, sp.Rational(1, 2)], [0, 0, 0], [0, 0, -r]])
    v0 = sp.ones(3, 1)
    S = sp.Matrix.hstack(X0*v0, Y0*v0, v0)
    assert S.det() == -sp.Rational(1, 2)
    X, Y = (sp.simplify(S.inv() * Q * S) for Q in (X0, Y0))
    C, line = commutator(X, Y), S.inv() * e1
    assert zero(X*v-e1) and zero(Y*v-e2) and zero(C*v)
    assert C.rank() == 1
    M, Ps = core_matrix(X, Y, X, Y)
    kernel = M.nullspace()
    assert len(kernel) == 2
    for k in kernel:
        for P in Ps:
            H = P.subs(dict(zip(unknowns, k)))
            assert zero((H * line).cross(line))
    Y0 = X0**2 - sp.trace(X0**2) * sp.eye(3) / 3
    S = sp.Matrix.hstack(X0*v0, Y0*v0, v0)
    X, Y = (S.inv() * Q * S for Q in (X0, Y0))
    assert zero(commutator(X, Y))
    M, Ps = core_matrix(X, Y, X, Y)
    kernel = M.nullspace()
    assert len(kernel) == 6
    for k in kernel:
        for P in Ps:
            H = P.subs(dict(zip(unknowns, k)))
            assert zero(commutator(H, X)) and zero(commutator(H, Y))
    print('PASS: rank-one symbolic calibration preserves im(C); rank-zero '
          'calibration commutes with X,Y. The general boundary cases use the written proof.')


def check_five_parameter_ansatz():
    a, b, c, d, h = sp.symbols('a b c d h')
    X = unit(0, 2) + a * unit(1, 0) + b * unit(2, 0)
    Y = unit(1, 2) + c * unit(0, 1) + d * unit(2, 1) + h * unit(2, 0)
    A, B = X + h * unit(2, 1), Y - h * unit(2, 0)
    S = sp.Matrix.hstack(v, X * v, Y * v)
    assert S.det() == 1
    for coordinate, target in zip((e1, e2, v), (A, B, sp.eye(3))):
        assert sp.Matrix.hstack(coordinate, X * coordinate, Y * coordinate) * S.inv() == target
    M, Ps = core_matrix(X, Y, A, B)
    s, t = unknowns[8:10]
    assert zero((M * sp.Matrix(unknowns))[:3, :] - sp.Matrix([
        s * (a * c - h), b * s - h * t, a * d * s]))

    # If h != 0 and P2 != 0, these three equations force d=0,h=ac,ac != 0.
    restricted = M.subs({d: 0, h: a*c})
    rows12 = [1, 3, 5, 6, 7, 8, 9, 10, 11, 12, 14, 17]
    determinant = sp.factor(restricted[rows12, :].det(method='domain-ge'))
    assert determinant == 6 * a**7 * c**6 * (a**4 * c**2 - b**3)

    # Parametrize every geometric root on ac != 0 by b=L^2,c=L^3/a^2.
    # Conversely L=a^2*c/b, so this does not omit a root or require a choice.
    L = sp.symbols('L', nonzero=True)
    special = {b: L**2, c: L**3/a**2, d: 0, h: L**3/a}
    Ms = M.subs(special, simultaneous=True)
    kernel = sp.Matrix([L**4/(2*a**2), L**2/(2*a), L**2, L/2,
                        L**4/a, L**5/(2*a**2), L**3/(3*a), L**3/(6*a),
                        -L**2/a**2, -L/a, L/a, 1])
    assert zero(Ms * kernel)
    rows11 = [1, 3, 5, 6, 7, 8, 9, 10, 11, 12, 15]
    assert sp.factor(Ms[rows11, list(range(11))].det(method='domain-ge')) == 6 * L**19/a**4
    substitutions = dict(zip(unknowns, kernel))
    Pvalues = [P.subs(special, simultaneous=True).subs(substitutions) for P in Ps]
    q = sp.Matrix([1, a/L, L])
    assert zero(X.subs(special, simultaneous=True) * q - L * q)
    assert zero(Y.subs(special, simultaneous=True) * q - L**2/a * q)
    assert zero(Pvalues[1] + L/a * Pvalues[2])
    assert all(zero(P * q - (P * q)[0] * q) for P in Pvalues)
    alpha = sp.Matrix([[L**3/a, L**4/(2*a*a), L**2/(2*a)]])
    beta = sp.Matrix([[L**2/a, L**3/(a*a), L/a]])
    assert zero(Pvalues[0] - (q*alpha-2*L**3*sp.eye(3)/(3*a)))
    assert zero(Pvalues[2] - (q*beta-L**2*sp.eye(3)/a))
    print('PASS: 12-minor = 6*a^7*c^6*(a^4*c^2-b^3); on its root locus, '
          '11-minor = 6*L^19/a^4, kernel dimension 1, and all P preserve (1,a/L,L).')
    print('PASS P2!=0 subcase; its centralizer obstruction is checked below.')


def check_p2_zero_branch():
    a, b, c, d, h, z = sp.symbols('a b c d h z')
    u, w = unknowns[10:]
    X = unit(0, 2) + a*unit(1, 0) + b*unit(2, 0)
    Y = unit(1, 2) + c*unit(0, 1) + d*unit(2, 1) + h*unit(2, 0)
    A, B = X+h*unit(2, 1), Y-h*unit(2, 0)
    M, Ps = core_matrix(X, Y, A, B)
    E = (M*sp.Matrix(unknowns)).subs({unknowns[8]: 0, unknowns[9]: 0})
    selected = sp.Matrix([E[10]-E[6], E[13], E[9], E[15], E[6],
                          E[16]+E[4]-E[12], E[12]])
    pivots = [unknowns[i] for i in (0, 2, 3, 4, 5, 6, 7)]
    determinant = sp.factor(selected.jacobian(pivots).det())
    assert determinant in (12*h, -12*h)
    p0 = (h-a*c)*u+b*c*z/h
    values = [p0, z, a*z+b*w/2, b*z/h, a*p0+b*z,
              (a*c-h)*z+b*c*w/2, 0, a*c*w/2]
    substitution = dict(zip(unknowns[:8], values))
    assert zero(selected.subs(substitution, simultaneous=True))
    R = E.subs(substitution, simultaneous=True)
    J1, J2, J3 = a*c*u+d*w, b*u+(a*c-h)*w, a*d*u+b*c*w
    assert zero(R[3:6, :] - sp.Matrix([J1, J2, J3]))
    assert sp.cancel(-R[8]-a*(a*c-h)*z) == 0
    assert sp.cancel(-h*(R[14]-a*J1)-a*(h*(h-a*c)*u+2*b*c*z)) == 0
    assert sp.cancel(-2*h*R[7]-(2*b*b*z+a*a*c*h*w)) == 0
    assert sp.cancel(h*(R[17]+J3)-((b*d+2*h*h-a*c*h)*z+b*c*h*w/2)) == 0
    assert sp.cancel(2*h*R[11]-(2*b*h*(h-a*c)*u+(2*b*b*c-2*a*d*h)*z
                               -h*(b*d+h*a*c)*w)) == 0
    M0 = M.subs({a: 0, b: 0})
    k = sp.Matrix([h, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0])
    assert zero(M0*k)
    nine = selected.col_join(sp.Matrix([E[4], E[17]])).subs({a: 0, b: 0})
    det9 = sp.factor(nine.jacobian(list(unknowns[:8])+[w]).det())
    assert det9 in (24*h**3, -24*h**3)
    A0 = unit(0, 2)+h*unit(2, 1)
    assert A0**2 == h*unit(0, 1) and A0**3 == sp.zeros(3)
    print('PASS P2=0: seven pivots +/-12h; reduced identities; '
          'a=b=0 has kernel P=(A^2,0,A) and a nonzero 9-minor +/-24h^3.')


def check_nonzero_p2_centralizer():
    a, L = sp.symbols('a L', nonzero=True)
    q = sp.Matrix([1, a/L, L])
    alpha = sp.Matrix([[L**3/a, L**4/(2*a*a), L**2/(2*a)]])
    beta = sp.Matrix([[L**2/a, L**3/(a*a), L/a]])
    P1, P3 = q*alpha-2*L**3*sp.eye(3)/(3*a), q*beta-L**2*sp.eye(3)/a
    m = sp.Matrix([0, a, -L**2])
    assert zero(alpha*m) and zero(beta*m)
    for phi in (sp.Matrix([[-a/L, 1, 0]]), sp.Matrix([[-L, 0, 1]])):
        H = m*phi-sp.trace(m*phi)*sp.eye(3)/3
        assert zero(commutator(H, P1)) and zero(commutator(H, P3))
    C = sp.Matrix.hstack(*[sp.Matrix(list(commutator(H, P1))).col_join(
        sp.Matrix(list(commutator(H, P3)))) for H in SL3])
    det6 = sp.factor(C[[0, 1, 2, 3, 9, 10], list(range(6))].det(method='domain-ge'))
    assert det6 == L**16/(8*a**7)
    print('PASS P2!=0: two symbolic traceless centralizers and 6-minor '
          'L^16/(8*a^7), hence c_P=2 throughout aL!=0.')



def check_zero_h_noncyclic():
    b, c, d = sp.symbols('b c d')
    X = unit(0, 2) + b*unit(2, 0)
    Y = unit(1, 2) + c*unit(0, 1) + d*unit(2, 1)
    M, Ps = core_matrix(X, Y, X, Y)
    kernel_t = sp.Matrix([0, 0, 0, 0, 0, 0, -b/3, b/3, 0, 1, -1, 0])
    kernel_w = sp.Matrix([0, 0, b/2, 0, 0, 0, 0, 0, 0, 0, 0, 1])
    assert zero(M*kernel_t)
    assert zero(M.subs({c:0,d:0})*kernel_w)


    def certify(name, matrix, kernel, sample, expected_rank):
        assert zero(matrix*kernel)
        assert kernel.rank() == 12-expected_rank
        specialized = matrix.subs(sample)
        columns = list(specialized.rref()[1])
        rows = list(specialized[:,columns].T.rref()[1])
        assert len(rows) == len(columns) == expected_rank
        minor = sp.factor(matrix[rows,columns].det(method='domain-ge'))
        print(name, 'rank',expected_rank,'rows',rows,'columns',columns,'minor',minor,flush=True)
        return minor


    def check():
        # Each displayed determinant is a unit on the indicated open chart.
        m1=certify('b*d != 0',M,kernel_t,{b:1,c:0,d:1},11)
        m2=certify('b*c != 0, d=0',M.subs(d,0),kernel_t,{b:1,c:1},11)
        m3=certify('b != 0, c=d=0',M.subs({c:0,d:0}),
                   sp.Matrix.hstack(kernel_t,kernel_w),{b:1},10)
        assert m1 != 0 and m1.free_symbols <= {b,d}
        assert m2 != 0 and m2.free_symbols <= {b,c}
        assert m3 != 0 and m3.free_symbols <= {b}
        assert all(len(sp.Poly(p,b,c,d).terms())==1 for p in (m1,m2,m3))

        # At b=0 the free variables are q,l,s,t,u,w with d*l=d*w=0.
        q,l,s,t,u,w=sp.symbols('q l s t u w')
        vector=sp.Matrix([c*l,q,0,l,0,0,0,0,s,t,u,w])
        N=vector.jacobian((q,l,s,t,u,w))
        m4=certify('b=0, d != 0',M.subs(b,0),N[:,[0,2,3,4]],{c:0,d:1},8)
        m5=certify('b=d=0',M.subs({b:0,d:0}),N,{c:0},6)
        assert m4 != 0 and m4.free_symbols <= {d}
        assert m5 != 0 and not m5.free_symbols
        assert len(sp.Poly(m4,b,c,d).terms())==1
        assert (m1,m2,m3,m4,m5)==(6*b**6*d,-6*b**7*c,-6*b**6,-6*d**3,-12)

        for k in (kernel_t,kernel_w):
            for P in Ps:
                value=P.subs({c:0,d:0}).subs(dict(zip(unknowns,k)))
                assert zero((value*e2).cross(e2))
        for P in Ps:
            value=P.subs(b,0).subs(dict(zip(unknowns,vector)))
            assert zero(value*e1)
        print('PASS all remaining nonzero core solutions preserve e2 (b!=0,c=d=0) '
              'or e1 (b=0).',flush=True)

        # Five additional identities are consequences of the original 81 equations.
        def extra(T):
            return [T[2,2]*e1,
                    T[1,1]*e2-T[2,1]*e1+T[1,0]*e1,
                    T[2,2]*e2+T[2,1]*e1,
                    T[2,2]*v+T[0,2]*e1/2,
                    T[2,0]*v+(T[0,1]+T[1,2])*e2]
        for slot in range(3):
            for H in SL3:
                G=[sp.zeros(3) for _ in range(3)];G[slot]=H
                T={(bb,dd):sp.Matrix(3,3,lambda aa,cc:-commutator(G[aa],F[cc])[bb,dd])
                   for bb in range(3) for dd in range(3)}
                assert all(zero(E) for E in extra(T))
        D=X**2-sp.trace(X**2)*sp.eye(3)/3
        assert zero(D-b*sp.diag(1,-2,1)/3)
        assert zero(commutator(Y,-D)*e1)
        assert commutator(X,Y)*e2 == sp.Matrix([d,0,b*c])
        Z=sp.Matrix(3,3,sp.symbols('z0:9'))
        assert zero(commutator(Z,D)-commutator(Z,X)*X-X*commutator(Z,X))
        print('PASS remaining identities: a nonzero t in b!=0,(c,d)!=(0,0) '
              'would force [Q3,X]=[Q3,D]=0 and 2t*(d,0,bc)=0, a contradiction.',flush=True)


    check()


if __name__ == '__main__':
    check_core_is_necessary()
    check_commuting_at_v_obstruction()
    check_lower_commutator_rank_controls()
    check_five_parameter_ansatz()
    check_p2_zero_branch()
    check_nonzero_p2_centralizer()
    check_zero_h_noncyclic()
    print('SCOPE: the entire five-parameter family is excluded from four-finite '
          'standard Frobenius windows; h!=0 is excluded from finite Frobenius itself. '
          'No assertion for arbitrary rank(T)=2 or every fixed-F input.')
