"""Scalar pencil, trace of the return map on off-diagonal Y,T."""

from itertools import product
from sympy import QQ

field = QQ.frac_field(*"a,b,c,d,u00,u01,u10,u11,r00,r01,r10,r11".split(","))
a, b, c, d, *rest = field.gens
A, B, C, D = ([z + 1, z] for z in (a, b, c, d))
I = range(2)
pairs = list(product(I, repeat=2))
u, r = (dict(zip(pairs, rest[i : i + 4])) for i in [0, 4])


def det(M):
    return M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]


def inv(M, i, j):
    return (-1) ** (i + j) * M[1 - j, 1 - i] / det(M)


delta = u[0, 0] * inv(u, 0, 0) - r[0, 0] * inv(r, 0, 0)


def transfer(inputs, first):
    """Complete diagonal entries, then solve for the next off-diagonal block.

    Slots i,l,n,j denote y,t,x,z respectively. The first pass reads
    (Y_i[n,j],T_l[n,j]) and writes (Z_j[i,l],X_n[i,l]).
    The second pass reverses these roles. Off-diagonal seeds have unit
    weight here. The factor lambda enters just once, in the first pass.
    """

    def evaluate(i, l, n, j):
        v, w = (
            (inputs[i, i, n, j][0], inputs[l, l, n, j][1])
            if first
            else (inputs[i, l, j, j][0], inputs[i, l, n, n][1])
        )
        if first:
            return (
                -A[l] * B[l] * inv(r, l, n) * D[n] * v + inv(u, i, n) * C[n] * w,
                -u[j, l] * A[l] * B[l] / C[j] * v + r[j, i] / D[j] * w,
            )
        return (
            u[n, i] * A[i] * v + B[i] * inv(r, i, j) * D[j] * C[j] * w,
            -r[n, l] / B[l] * v - inv(u, l, j) * C[j] * D[j] / A[l] * w,
        )

    # Each summation contracts the index absent from the given equation.
    def rhs(i, l, n, j):
        return (
            (
                -sum(evaluate(i, l, k, j)[0] for k in I),
                -sum(evaluate(i, l, n, k)[1] for k in I),
            )
            if first
            else (
                -sum(evaluate(k, l, n, j)[0] for k in I),
                -sum(evaluate(i, k, n, j)[1] for k in I),
            )
        )

    # A diagonal row pair sees only its own diagonal unknowns.
    for i, j in pairs:
        s = (i, i, j, j)
        p, q = rhs(*s)
        inputs[s] = (1, 0)
        e, g = evaluate(*s)
        inputs[s] = (0, 1)
        f, h = evaluate(*s)
        t = e * h - f * g
        inputs[s] = ((h * p - f * q) / t, (e * q - g * p) / t)
    out = dict.fromkeys(product(I, repeat=4), (0, 0))
    for i, j in pairs:
        l, n = (1 - i, j) if first else (i, 1 - j)
        p, q = rhs(i, l, n, j)
        out[i, l, n, j] = (
            (p / (A[i] - A[l]), q / (B[l] - B[i]))
            if first
            else (q / (D[j] - D[n]), p / (C[n] - C[j]))
        )
    return out


trace = 0
for i, j, h in product(I, repeat=3):
    s = (i, i, 1 - j, j)
    x = dict.fromkeys(product(I, repeat=4), (0, 0))
    x[s] = (1 - h, h)
    trace += transfer(transfer(x, True), False)[s][h]
assert (trace - 4) * delta == 4 * (b - a) * (d - c)
print("PASS: eight diagonal entries over QQ(a,b,c,d,u00,...,r11)")
