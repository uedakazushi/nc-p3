"""Exact checks of the finite-edge kernels on double and triple local factors."""

from itertools import combinations, combinations_with_replacement
import sympy as s


def triple_family():
    a, x, y, z, u, v, w, t, r = s.symbols("a x y z u v w t r")
    equations = s.Matrix(
        [
            x - u,
            y + (1 - a) * x * u,
            z - y * w,
            v + a * x * u,
            w - z * v,
            x * v + y * u + x * w + z * u + y * v + z * w,
        ]
    )
    sub = {x: t, u: t, y: (a - 1) * t**2, v: -a * t**2, w: -z * a * t**2}
    f = equations.xreplace(sub).expand()
    assert f[:5] == [0, 0, (z * (1 + a * (a - 1) * t**4)).expand(), 0, 0]
    assert f[5].coeff(z, 2) == -a * t**2
    assert f[5].subs(z, 0) == (-(t**3) - a * (a - 1) * t**4).expand()
    sep = equations.jacobian([u, v, w])[3:, :].det()
    assert (sep - y - z + a * x * (x + y + z * (x + z))).expand() == 0
    assert sep.subs({x: t, y: 0, z: 0}).coeff(t, 2) == -a
    assert sep.xreplace(sub).subs(z, 0).expand().coeff(t, 2) == -1
    g = 2 * r**2 - r * t - t**2 - a * (r - t) ** 2
    coeff = (g * g.xreplace({t: r, r: t})).expand().coeff(r, 2).coeff(t, 2)
    assert (coeff - 6 * (1 - a + a**2)).expand() == 0
    print("PASS over Q[a]: local length, separator and self contribution")


def factors(r):
    z, t = s.symbols("z t")
    other = set(range(1, 7 - r))
    for i in range(r + 1):
        for subset in combinations(sorted(other), 3 - i):
            x, y = z**i, z ** (r - i)
            if i == 1:
                x, y = z - t, sum(t**b * z ** (r - 1 - b) for b in range(r))
            elif i == 2 and r == 3:
                y, x = z - t, z * z + z * t + t * t
            x *= s.prod(z - j for j in subset)
            y *= s.prod(z - j for j in other - set(subset))
            n = int(s.binomial(r, i))
            diff = (x * y - z**r * s.prod(z - j for j in other)).expand()
            assert all(diff.coeff(t, b) == 0 for b in range(n))
            yield n, [
                s.Matrix(n, 4, lambda j, k: f.expand().coeff(z, 3 - k).coeff(t, j))
                for f in [x, y]
            ]


def verify(r):
    data = list(factors(r))
    assert sum(n for n, _ in data) == 20
    blocks = []
    start = 0
    for n, _ in data:
        blocks.append(range(start, start + n))
        start += n
    pairs = [
        [(idx[i], idx[j - i]) for i in range(j + 1)]
        for idx in blocks
        for j in range(len(idx))
    ]
    one = s.zeros(20, 1)
    for idx in blocks:
        one[idx.start] = 1

    def mul(a, b):
        return s.Matrix([sum(a[i] * b[j] for i, j in row) for row in pairs])

    def times(A, B):
        return s.Matrix(
            20,
            20,
            lambda i, j: sum(
                A[p, q] * B[k, l] for p, k in pairs[i] for q, l in pairs[j]
            ),
        )

    def diagonal(A):
        return s.Matrix([sum(A[i, j] for i, j in row) for row in pairs])

    def op(a):
        return s.Matrix.hstack(*(mul(a, v) for v in s.eye(20).columnspace()))

    triples = list(combinations(range(6), 3))
    W = s.zeros(20)
    for i, T in enumerate(triples):
        W[i, triples.index(tuple(sorted(set(range(6)) - set(T))))] = (-1) ** (
            sum(T) - 3
        )

    def projection(X):
        # X times a polynomial of degree at most two, in descending order.
        a, b, c, d = [X[:, i] for i in range(4)]
        coeff = [a, b, c, d]

        def prod(indices):
            val = one
            for i in indices:
                if not 0 <= i <= 3:
                    return s.zeros(20, 1)
                val = mul(val, coeff[i])
            return val

        from itertools import permutations

        def exterior(T):
            return sum(
                (
                    s.LeviCivita(*p) * prod([T[i] - p[i] for i in range(3)])
                    for p in permutations(range(3))
                ),
                s.zeros(20, 1),
            )

        E = s.Matrix.hstack(*(exterior(T) for T in triples))
        mon = list(combinations_with_replacement(range(4), 3))
        V = s.Matrix.hstack(*(prod(I) for I in mon))
        H = -3 * s.eye(20)
        for i in range(4):
            diff = s.Matrix.hstack(
                *(
                    (
                        I.count(i) * prod(list(I[: I.index(i)] + I[I.index(i) + 1 :]))
                        if i in I
                        else s.zeros(20, 1)
                    )
                    for I in mon
                )
            )
            H += diff * V.inv() * op(coeff[i])
        assert H * H == 9 * s.eye(20)
        return E, H

    E, G = projection(s.Matrix.vstack(*(m[0] for _, m in data)))
    F, L = projection(s.Matrix.vstack(*(m[1] for _, m in data)))
    F = -F
    delta = E * W * F.T
    assert delta == delta.T
    tau = delta.inv() * one
    J = diagonal(delta)
    K = delta * G.T
    assert K.T == -delta * L.T and diagonal(K).is_zero_matrix
    B = times(E * W * E.T, F * W * F.T)
    C = times(K, K.T)
    assert B * tau == J and C * tau == 9 * J
    for idx in blocks:
        assert (tau[idx, :].T * B[idx, idx] * tau[idx, :])[0] == 0
        assert (tau[idx, :].T * C[idx, idx] * tau[idx, :])[0] == len(idx) * (
            len(idx) - 1
        )
    T = [
        sum((E[i, :].T * (W * F[j, :].T).T for i, j in row), s.zeros(20))
        for row in pairs
    ]
    for k in (2, 1):
        prev = list(combinations(range(6), k + 1))
        curr = list(combinations(range(6), k))
        maps = []
        for i in range(6):
            U = s.zeros(len(prev), len(curr))
            for j, I in enumerate(curr):
                if i not in I:
                    U[prev.index(tuple(sorted((i,) + I))), j] = (-1) ** sum(
                        b < i for b in I
                    )
            maps.append(U)
        T = [sum((U.T * M * U for U in maps), s.zeros(len(curr))) / (3 - k) for M in T]
        val = s.Matrix(20, 20, lambda i, j: s.trace(T[i] * T[j]))
        sq = times(delta, delta)
        assert val == (C + 3 * sq if k == 2 else J * J.T + C - B + 2 * sq)
    print(
        "PASS over Q: multiplicity",
        r,
        "lengths",
        [len(I) for I in blocks],
        "kernel and trace identities",
    )


if __name__ == "__main__":
    triple_family()
    verify(2)
    verify(3)
