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
    assert v != 0
    for d in (num, den):
        for y in s.factor_list(d)[1]:
            assert y[0] in (t, t - 1, t + 1)


def zero(A):
    assert A.applyfunc(s.cancel).is_zero_matrix


@lru_cache(None)
def inputs():
    sol, forms, J, (S, mixed, B) = solve([e, e, e, t * e])
    vs = [z for z in base if z not in sol]
    assert len(vs) == 24
    for v in sol.values():
        unit(v.as_numer_denom()[1])
    mon = [B[i] * u * b for i in range(4) for u, b in product(h[i - 2], h[i - 1])]
    W = s.Matrix.hstack(*(coefficients(v, 3) for v in mon))
    Y = s.Matrix.hstack(
        coefficients(S, 3).jacobian(q), *(coefficients(v, 3) for v in mixed)
    )
    for M in (J, W):
        unit(M.extract(M.T.rref()[1], M.rref()[1]).det(method="domain-ge"))
    K = s.Matrix.hstack(*J.nullspace())
    N = s.Matrix.hstack(*W.T.nullspace()).T
    V = s.Matrix.hstack(*W.nullspace())
    for x in list(K) + list(N) + list(V):
        unit(x.as_numer_denom()[1])
    full = (N * Y * K).subs(sol).expand()
    H = s.Matrix(list(full)).jacobian(vs)
    ii = H.rref()[1]
    assert len(ii) == 15
    H1 = H[:, ii]
    ir = H1.T.rref()[1]
    unit(H1[ir, :].det(method="domain-ge"))
    U = (H1[ir, :].inv() * H[ir, :]).applyfunc(s.cancel)
    zero(H - H1 * U)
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
    c2 = coefficients(S, 2).xreplace(dict.fromkeys(q, 0))
    x = -J.extract(Jrows, I).inv() * c2[Jrows, :]
    b = s.zeros(40, 1)
    for i, j in zip(I, x):
        b[i] = j
    R = (P * b[:24, :] + C[:, ix] * w).subs(sol).expand()
    ker = s.Matrix.hstack(*U.nullspace())
    zero(D.jacobian(vs) * ker)
    T = (R.jacobian(vs) * ker).applyfunc(s.cancel)
    assert D[1] != 0
    zero(D[1] * T - D * T[1, :])
    D, R = D.xreplace(sub), R.xreplace(sub).applyfunc(s.cancel)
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
    return M, D, R, F, G


if __name__ == "__main__":
    inputs()
