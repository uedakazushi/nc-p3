#!/usr/bin/env python3
"""2026-12-03 / v1. Exact contraction identities and neighboring edge fibers."""

from itertools import product

import sympy as sp

from check_finite_edge_completion_moment import INDEX, commutator
from check_finite_edge_completion_search import fixed_input
from check_marked_completion_frobenius import rotate_completion
from check_rank_z_one_boundary_family import family, mixed_window


def linear(triple, coefficients):
    return sum((x*M for x, M in zip(coefficients, triple)), sp.zeros(3))


def symbolic_contraction():
    # Work coefficient by coefficient in the three external contraction vectors.
    # Each identity is trilinear. Testing the 27 basis inputs is exhaustive.
    G, F, Q, P = [tuple(sp.Matrix(3, 3, sp.symbols(f"{t}{a}_0:9"))
                        for a in range(3)) for t in ("g", "f", "q", "p")]
    residual = {(a, b, c, d): commutator(G[a], F[c])[b, d]+commutator(Q[b], P[d])[a, c]
                for a, b, c, d in INDEX}
    basis = [sp.eye(3)[:, i] for i in range(3)]
    for a, b, c in product(range(3), repeat=3):
        z, l, y = basis[a].T, basis[b].T, basis[c]
        contracted = l*commutator(linear(G, z), linear(F, y))
        contracted += sp.Matrix([[(z*commutator(linear(Q, l), pd)*y)[0] for pd in P]])
        assert contracted == sp.Matrix([[residual[a, b, c, d] for d in range(3)]])
    for b, c, d in product(range(3), repeat=3):
        l, y, w = basis[b].T, basis[c], basis[d]
        contracted = commutator(linear(Q, l), linear(P, w))*y
        contracted += sp.Matrix([(l*commutator(ga, linear(F, y))*w)[0] for ga in G])
        assert contracted == sp.Matrix([residual[a, b, c, d] for a in range(3)])
    print("PASS both universal trilinear contractions in all 27 basis inputs.")


def frame_window(frame, steps):
    for _ in range(steps):
        frame = rotate_completion(*frame)
    return mixed_window(frame[1], frame[2])


def kernel_matrix(M):
    basis = M.nullspace()
    return sp.Matrix.hstack(*basis) if basis else sp.zeros(M.cols, 0)


def eigenspace_fibers(frame, l, y):
    G, F, Q, P = frame
    assert all(commutator(G[a], F[c])[b, d]+commutator(Q[b], P[d])[a, c] == 0
               for a, b, c, d in INDEX)
    C, T = linear(Q, l), linear(F, y)
    i, j = next(i for i, x in enumerate(l) if x), next(j for j, x in enumerate(y) if x)
    c, lam = (C*y)[j]/y[j], (l.T*T)[i]/l[i]
    assert C*y == c*y and l.T*T == lam*l.T
    left = kernel_matrix(C.T-c*sp.eye(3))
    right = kernel_matrix(T-lam*sp.eye(3))
    U = sp.Matrix.hstack(*(linear(G, z).T*l for z in left.columnspace()))
    V = sp.Matrix.hstack(*(linear(P, w)*y for w in right.columnspace()))
    assert (T.T-lam*sp.eye(3))*U == sp.zeros(3, U.cols)
    assert (C-c*sp.eye(3))*V == sp.zeros(3, V.cols)
    # Project to the two quotients without choosing an arbitrary complement.
    ker_u = kernel_matrix(U-l*U[i, :]/l[i])
    ker_v = kernel_matrix(V-y*V[j, :]/y[j])
    lifted_u = (-U[i, :]/l[i]).col_join(left)*ker_u
    lifted_v = (-V[j, :]/y[j]).col_join(right)*ker_v
    at_l = sp.Matrix.vstack(sp.Matrix([-c]), l)
    at_y = sp.Matrix.vstack(sp.Matrix([-lam]), y)
    incoming = sp.kronecker_product(sp.eye(4), at_l).T*frame_window(frame, 3)
    outgoing = sp.kronecker_product(at_y, sp.eye(4)).T*frame_window(frame, 1)
    for actual, lift in ((incoming, lifted_u), (outgoing, lifted_v)):
        assert actual.T*lift == sp.zeros(6, lift.cols)
        assert lift.rank() == lift.cols == 4-actual.rank()
    m, n = left.cols, right.cols
    assert ker_u.cols >= m-n+1 and ker_v.cols >= n-m+1
    return (m, n, ker_u.cols, ker_v.cols), lifted_v


def main():
    symbolic_contraction()
    l, y = sp.eye(3)[:, 0], sp.eye(3)[:, 2]
    zero = (sp.zeros(3),)*3
    for m, n in product(range(1, 4), repeat=2):
        C = sp.diag(*(list(range(1, 4-m))+[0]*m))
        T = sp.diag(*([0]*n+list(range(1, 4-n))))
        C -= sp.trace(C)*sp.eye(3)/3
        T -= sp.trace(T)*sp.eye(3)/3
        F = (fixed_input()[0], fixed_input()[1], T)
        Q = (C, fixed_input()[2], fixed_input()[1])
        data, _ = eigenspace_fibers((zero, F, Q, zero), l, y)
        assert data == (m, n, m, n)
    print("PASS nine physical pairs realize all (m,n) in {1,2,3} squared.")
    frame = family(sp.Integer(1))
    l, y = sp.Matrix([1, -1, 0]), sp.eye(3)[:, 2]
    for expected in ((2, 2, 1, 1), (2, 2, 1, 1), (2, 2, 1, 2)):
        dims, successor = eigenspace_fibers(frame, l, y)
        assert dims == expected
        print("PASS nonzero completion, actual neighboring kernel dimensions:", dims)
        if successor.cols == 1:
            l, y = y, successor[1:, :]
            frame = rotate_completion(*frame)
    x, d, n, r = sp.symbols("x d n r")
    M = x*sp.eye(3)+linear(fixed_input(), (d, n, r))
    assert M[:2, 1:].det() == n**2
    assert [(M.extract(pair, pair).det().subs(n, 0)).expand()
            for pair in ((0, 1), (0, 2), (1, 2))] == [x**2-d*x, x**2-d**2, x**2+d*x]
    print("PASS fixed F has only [v] as a noncyclic physical direction.")


if __name__ == "__main__":
    main()
