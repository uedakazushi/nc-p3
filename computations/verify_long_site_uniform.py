"""One chart for all ratios except 0, 1, -1. Work in Q[t,1/(t^3-t)]."""

from verify_long_site_obstructions import (
    s,
    solve,
    base,
    coefficients,
    q,
    h,
    e,
    product,
    L,
)
from verify_long_site_orthogonal import run, sing
from verify_long_site_orthogonal_ranks import matrix
from functools import lru_cache

t = s.Symbol("t", nonzero=True)
a = s.symbols("a:15")
corners = [0, 3, 5, 8]
pairs = [[2, 10], [7, 11], [4, 13], [6, 14]]
middle = [1, 9, 12]


def unit(v):
    num, den = s.cancel(v).as_numer_denom()
    assert num != 0 and den != 0
    for d in (num, den):
        for y in s.factor_list(d)[1]:
            assert y[0] in (t, t - 1, t + 1)


def zero(A):
    assert A.applyfunc(s.cancel).is_zero_matrix


def regular(M):
    # Only units of QQ[t,1/(t^3-t)] are allowed in denominators.
    for d in {s.cancel(x).as_numer_denom()[1] for x in M}:
        unit(d)


def kernel(M, rank):
    pivots = M.rref()[1]
    assert len(pivots) == rank
    free = [i for i in range(M.cols) if i not in pivots]
    K = s.Matrix.hstack(*M.nullspace())
    regular(K)
    assert K[free, :] == s.eye(len(free))
    zero(M*K)
    return K


@lru_cache(None)
def inputs(include_full=False):
    sol, forms, J, (S, mixed, B) = solve([e, e, e, t * e])
    vs = [z for z in base if z not in sol]
    assert len(vs) == 24
    first = coefficients(S, 1)
    pivot = first.jacobian(list(sol))
    assert pivot.shape == (8,8)
    assert s.cancel(pivot.det(method="domain-ge") + t**3*(t+1)) == 0
    regular(sol.values())
    zero(first.subs(sol))
    mon = [B[i] * u * b for i in range(4) for u, b in product(h[i - 2], h[i - 1])]
    W = s.Matrix.hstack(*(coefficients(v, 3) for v in mon))
    Y = s.Matrix.hstack(
        coefficients(S, 3).jacobian(q), *(coefficients(v, 3) for v in mixed)
    )
    for M, det in ((J, -t**9), (W, t**7)):
        minor = M.extract(M.T.rref()[1], M.rref()[1]).det(method="domain-ge")
        assert s.cancel(minor-det) == 0
    K = kernel(J, 21)
    left = kernel(J.T, 21)
    N = kernel(W.T, 15).T
    V = kernel(W, 15)
    c2 = coefficients(S, 2).xreplace(dict.fromkeys(q, 0))
    zero(forms - (left.T*c2).subs(sol))
    full = (N * Y * K).subs(sol).expand()
    H = s.Matrix(list(full)).jacobian(vs)
    ii = H.rref()[1]
    assert len(ii) == 15
    H1 = H[:, ii]
    ir = H1.T.rref()[1]
    assert s.cancel(H1[ir, :].det(method="domain-ge") - 8*(t-1)/t**7) == 0
    U = (H1[ir, :].inv() * H[ir, :]).applyfunc(s.cancel)
    regular(U)
    assert U[:, ii] == s.eye(15)
    zero(H - H1 * U)
    zero(s.Matrix(list(full)) - H*s.Matrix(vs))
    assert list((U * s.Matrix(vs)).extract(corners, [0])) == [b[1, 1] for b in L]
    sub = dict.fromkeys(vs, 0)
    sub.update(dict(zip([vs[i] for i in ii], a)))
    A = a[0] * a[5] - a[3] * a[8]
    F = A - t * a[10] * a[11] - a[10] * a[7] + t * a[11] * a[2]
    G = -A + (a[14] * a[4] - a[13] * a[6]) / t
    coord = dict(zip(a, U * s.Matrix(vs)))
    zero(forms - s.Matrix([F, G, (1 + t) * (F + G) / t]).xreplace(coord))
    M = full.extract([*range(14), 15, 16], [*range(14), 16, 18]).xreplace(sub)
    z = s.zeros(40, 1)
    for i, b in zip(
        [0, 6, 12, 18, 24, 26, 28, 30, 32, 36],
        [t, 1, t, t, 1 - t, -2 * t * t, t * t - t, -2, t + 1, t + 1],
    ):
        z[i] = b
    z = z / (t + 1)
    zero(J * z)
    ix = W.rref()[1]
    iy = W.T.rref()[1]
    w = -W.extract(iy, ix).inv() * (Y * z)[iy, :]
    zero((W[:, ix] * w + Y * z).subs(sol))
    C = s.Matrix.hstack(*(coefficients(v, 4) for v in mon))
    D = (C * V).subs(sol).expand()
    P = s.Matrix.hstack(*[s.hessian(l, q) * z[:24, :] for l in coefficients(S, 4)]).T
    zero(P * K[:24, :])
    I = J.rref()[1]
    Jrows = J.T.rref()[1]
    x = -J.extract(Jrows, I).inv() * c2[Jrows, :]
    b = s.zeros(40, 1)
    for i, j in zip(I, x):
        b[i] = j
    R = (P * b[:24, :] + C[:, ix] * w).subs(sol).expand()
    ker = kernel(U, 15)
    zero(D.jacobian(vs) * ker)
    T = (R.jacobian(vs) * ker).applyfunc(s.cancel)
    assert D[1] != 0
    # Test all rows, even when the first nontrivial entry specializes to zero.
    for i, row in enumerate(D):
        if row != 0:
            zero(row * T - D * T[i, :])
    D, R = D.xreplace(sub), R.xreplace(sub).applyfunc(s.cancel)
    for Z in (M, D, R, b, w):
        regular(Z)
    assert list(D) == [
        0,
        -a[11] * t,
        -a[13],
        -a[5],
        a[10] * t,
        0,
        a[3] * t,
        0,
        a[14],
        a[8],
        0,
        0,
        -a[0] * t,
        0,
        0,
        0,
    ]
    print(
        "PASS: regular charts, projection, equations, translations and polar direction",
        flush=True,
    )
    if include_full:
        return full.xreplace(sub), F, G
    return M, D, R, F, G


if __name__ == "__main__":
    inputs()
