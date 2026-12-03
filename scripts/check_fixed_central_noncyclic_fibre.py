#!/usr/bin/env python3
"""2026-12-03 / v1. Physical noncyclic-central fibers for the fixed D,N,R.

Check universal identities and the full one-sided cross kernel on rational
inputs. The univariate eigenspace conditions and the original six edge
relations are checked independently. Only the one-sided cross equations are
assumed, so controls need not extend to full windows.
"""

import sympy as sp

from check_finite_edge_completion_moment import SL3, commutator
from check_finite_edge_completion_search import fixed_input
from check_marked_completion_frobenius import rotate_completion
from check_rank_z_one_boundary_family import mixed_window
from check_split_commuting_reduction import CROSS, operator


def zero(matrix):
    return all(sp.expand(x) == 0 for x in matrix)


def universal():
    F = fixed_input()
    H = sp.Matrix(3, 3, sp.symbols("h0:9"))
    blocks = {(i, j): sp.Matrix([[commutator(H, M)[i, j] for M in F]])
              for i, j in ((0, 1), (2, 1), (1, 2), (1, 0))}
    assert blocks[0, 1] == sp.Matrix([[H[0, 1], H[0, 0]-H[1, 1], 0]])
    assert blocks[2, 1] == sp.Matrix([[-H[2, 1], H[2, 0], -H[0, 1]]])
    assert blocks[1, 2] == sp.Matrix([[H[1, 2], H[1, 1]-H[2, 2], 0]])
    assert blocks[1, 0] == sp.Matrix([[-H[1, 0], -H[2, 0], H[1, 2]]])
    u = sp.Matrix(sp.symbols("u1:4"))
    rho = sp.Matrix([sp.symbols("r1:4")])
    z = sp.Matrix([sp.symbols("z1:4")])
    shift = sp.symbols("b")
    X = shift*sp.eye(3)+u*rho
    assert zero(z*commutator(H, X)-(z*H*u)[0]*rho+(z*u)[0]*rho*H)
    print("PASS universal physical commutator and all four signed block rows.")


def triple(blocks, coefficients):
    return tuple(sum((coefficients[8*i+j]*basis for j, basis in enumerate(SL3)),
                     sp.zeros(3)) for i in range(blocks))


def fiber_controls(side, u, rho):
    # Fix either endpoint and select only the two requisite physical blocks.
    shift = -(rho*u)[0]/3
    X = shift*sp.eye(3)+u*rho
    null = sp.zeros(3)
    if side == "B":
        M = operator(fixed_input(), null, X)
        rows = [i for i, (_, b, _, d) in enumerate(CROSS) if b in (0, 2) and d == 1]
        cols = list(range(40))  # G1,G2,G3,Q1,Q3
        rotated = 2
    else:
        M = operator(fixed_input(), X, null)
        rows = [i for i, (_, b, _, d) in enumerate(CROSS) if b == 1 and d in (0, 2)]
        cols = [*range(24), *range(40, 56)]  # G1,G2,G3,P1,P3
        rotated = 3
    kernel = M[rows, cols].nullspace()
    assert kernel and len(rows) == 18 and len(cols) == 40
    row_basis = u.T.nullspace()
    assert len(row_basis) == (3 if u == null[:, 0] else 2)
    e2 = sp.eye(3)[:, 1]
    fixed = sp.Matrix.vstack(sp.Matrix([-shift]), e2)
    widths = set()
    for k in kernel:
        G1, G2, G3, T1, T3 = triple(5, k)
        G = G1, G2, G3
        Q = (T1, null, T3) if side == "B" else (null, X, null)
        P = (null, X, null) if side == "B" else (T1, null, T3)
        frame = G, fixed_input(), Q, P
        for _ in range(rotated):
            frame = rotate_completion(*frame)
        W = mixed_window(frame[1], frame[2])
        projected = []
        for y in row_basis:
            H = sum((y[i]*G[i] for i in range(3)), null)
            moving = sp.Matrix.vstack(sp.Matrix([-H[1, 1]]), y)
            expected = sp.zeros(6, 1)
            if side == "B":
                evaluation = sp.kronecker_product(fixed, moving).T*W
                expected[2] = rho[0]*(y.T*T3*u)[0]
            else:
                evaluation = sp.kronecker_product(moving, fixed).T*W
                expected[3] = -rho[0]*(y.T*T1*u)[0]
            assert evaluation.T == expected
            projected.append(expected)
        dimension = len(row_basis)-sp.Matrix.hstack(*projected).rank()
        endpoint = (sp.kronecker_product(fixed, sp.eye(4)) if side == "B"
                    else sp.kronecker_product(sp.eye(4), fixed))
        assert 4-(endpoint.T*W).rank() == dimension
        widths.add(dimension)
    if u == null[:, 0]:
        assert widths == {3}
    elif rho[2] or not rho[0]:
        assert widths == {2}
    else:
        assert widths == {1, 2}  # both possibilities for this one-sided system
    print(f"PASS {side}: rho={tuple(rho)}, image={tuple(u)}, "
          f"kernel={len(kernel)}, vector fiber dimensions={sorted(widths)}")


def main():
    universal()
    for side in ("A", "B"):
        for u, rho in (
            ((1, -1, 2), (1, 2, 3)),    # semisimple rank-one shift
            ((1, -1, 2), (1, 3, 1)),    # nilpotent rank-one shift
            ((0, 0, 1), (2, 0, 1)),     # image kv, rho(v) nonzero
            ((1, -1, 2), (0, 1, 0)),    # physical repeated eigenplane
            ((1, -1, 2), (2, 1, 0)),    # remaining boundary
            ((0, 0, 0), (0, 0, 0)),     # scalar endomorphism
        ):
            fiber_controls(side, sp.Matrix(u), sp.Matrix([rho]))


if __name__ == "__main__":
    main()
