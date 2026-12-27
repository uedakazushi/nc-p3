#!/usr/bin/env python3
"""All shift lifts on the two period-one planes in Q_{4,2}, including their intersection.

Use rational functions with formal square roots.  Reductions are in the
Laurent ring, also on the loci where individual tensor entries vanish.
"""

from itertools import product
import sympy as s
from verify_negative_component_quotient import K, a, b, d, z, coefficients, words

X, Y, Z = s.symbols("X Y Z")


def lift(u, m):
    return [s.eye(4)[:, [i ^ j for i in K]] * s.diag(*r) for j, r in zip(u, m)]


A = lift([2, 2, 3, 3], [[1, (-1) ** j, X, -((-1) ** j) * X] for j in K])
B = lift(
    [3, 3, 2, 2],
    [[1, 1, Y, -Y / z], [1, -1 / z, Y / z, Y / z], [1, 1, Y, -Y / z], [1, -z, Y, Y]],
)
C = lift(
    [0, 1, 1, 0],
    [
        [1, s.I * a, Z, s.I * Z / a],
        [1, s.I / a, -Z, s.I * Z / a],
        [1, s.I * a, -Z, -s.I * Z / a],
        [1, -s.I * a, Z, s.I * a * Z],
    ],
)
J = s.diag(1, 1, -1, -1)


def verify_shift(M, u, params, root, square, nu):
    H = s.Matrix(2, 2, params[:4])
    D = s.factor(H.det())
    W = coefficients(H, params[4])
    # The top multiplier in the raw linear lift.
    factor = square if M is A else square / params[4] if M is B else a
    for w in words:
        v = tuple(j ^ k for j, k in zip(w, u))
        prod = s.prod(M[j].subs(z, params[4])[v[j], w[j]] for j in K)
        assert (
            s.factor(prod.subs(root**2, square) * W[w] - factor * W[v[-1:] + v[:-1]])
            == 0
        )
    power = M[3] * M[2] * M[1] * M[0]
    assert (power.subs(root**2, square) + factor * nu).applyfunc(s.factor) == s.zeros(4)
    assert D != 0


def degree_zero(P, Q):
    return [P[j - 1] * Q[j - 1].inv() for j in K]


def commutator(P, Q, j):
    return P[(j + 1) % 4] * Q[j] * P[j].inv() * Q[j].inv()


def projective(M, expected, special=False):
    diff = (M - M[0, 0] * expected).applyfunc(s.cancel)
    assert M[0, 0] != 0
    for x in diff:
        if special:
            x = s.cancel(x.subs({z: -(a**2), Y: a * X}))
            x = (
                x.as_numer_denom()[0]
                .expand()
                .subs({X**2: 2 * a**2 / (a**2 + 1), Z**2: -a})
            )
        else:
            x = x.as_numer_denom()[0].expand().subs(Y**2, -z * X**2)
        assert s.factor(x) == 0, (M, expected, x)


def stabilizers():
    T = degree_zero(B, A)
    U = degree_zero(C, A)
    for j in K:
        projective(T[j] ** 2, J)
        projective(commutator(T, A, j), s.eye(4))
        projective(U[j] ** 2, s.eye(4), True)
        projective(commutator(T, C, j), J, True)


def quadric():
    # The 28-term tensor, specified by its first two letters and the order
    # of the final two, is checked via the three adjacent relation spaces.
    m = s.Symbol("m")
    pairs = ((0, 1), (1, 0), (2, 3), (3, 2))

    def relations(mu):
        R = s.zeros(6, 16)
        for k, (i, j) in enumerate(product([0, 1], [2, 3])):
            R[k, 4 * i + j], R[k, 4 * j + i] = 1, -1
        for j, c in enumerate([-mu, mu, 1, -1]):
            i, l = pairs[j]
            R[4, 4 * i + l], R[5, 4 * i + l] = 1, c
        return R

    # Construct via the coefficient of hXYZW in (U-mT) times the word.
    def trace(w, power=0):
        if power >= 2:
            return 0
        for j, (a, b) in enumerate(zip(w, w[1:])):
            if a == b:
                return 0
            if a > b:
                return -trace(w[:j] + (b, a) + w[j + 2 :], power) + (
                    trace(w[:j] + w[j + 2 :], power + 1) if a ^ b == 1 else 0
                )
        return int(power == 1 and w == (0, 1, 2, 3))

    V = {
        w: sum(c * trace(q + w) for q, c in zip(pairs, [1, -1, -m, m]))
        for w in product(K, repeat=4)
    }
    for j in range(3):
        rel = relations((-1) ** j * m)
        for v in rel.nullspace():
            for u in product(K, repeat=2):
                assert (
                    s.expand(
                        sum(
                            v[4 * i + l] * V[u[:j] + (i, l) + u[j:]]
                            for i, l in product(K, repeat=2)
                        )
                    )
                    == 0
                )
    for pi, char in [([0, 1, 3, 2], -1), ([1, 0, 2, 3], 1), ([2, 3, 0, 1], -m)]:
        for w, e in V.items():
            u = tuple(pi[j] for j in w)
            diff = s.expand((-1) ** (u[-1] // 2) * e - char * V[u[-1:] + u[:-1]])
            if pi[0] == 2:
                diff = s.rem(diff, m**2 + 1, m)
            assert diff == 0, (w, e, diff)
    assert V[0, 1, 0, 1] == -2 * m


def axis():
    had = s.Matrix([[1, 1], [1, -1]])
    bases = [s.diag(had, s.eye(2)), s.diag(s.eye(2), had)] * 2
    W = coefficients(s.Matrix([[a, b], [s.Symbol("c"), a]]), z)
    weights = [[1, -1, 0, 0], [0, 0, -1, 1]] * 2
    for w in product(K, repeat=4):
        if sum(weights[j][i] for j, i in enumerate(w)) == 0:
            continue
        coef = sum(c * s.prod(bases[j][w[j], v[j]] for j in K) for v, c in W.items())
        assert s.cancel(coef) == 0
    H = [B.inv() * s.diag(*d) * B for B, d in zip(bases, weights)]
    for M in [A, B]:
        for j in K:
            assert H[(j + 1) % 4] * M[j] == -M[j] * H[j]


if __name__ == "__main__":
    axis()
    quadric()
    c = -a - d - b * z
    verify_shift(A, [2, 2, 3, 3], [a, b, c, d, z], X, (a * d - b * c) / (z - 1), -J)
    c = -z * (a + b + d)
    verify_shift(
        B, [3, 3, 2, 2], [a, b, c, d, z], Y, -z * (a * d - b * c) / (z - 1), -J
    )
    verify_shift(C, [0, 1, 1, 0], [a, 1, a**2, -a, -(a**2)], Z, -a, -s.I * s.eye(4))
    stabilizers()
    print("All three shifts, normalized powers and the two stabilizer jumps verified.")
