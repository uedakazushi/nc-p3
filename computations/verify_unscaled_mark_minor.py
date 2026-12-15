"""Adjacent projection bound from the unscaled two-mark equations over Q."""

from sympy import Matrix, diag, symbols, factor
from itertools import product

A0, B0, C0, D0, S, T0, G, H, I, F, x, y, z = symbols("a b c d sigma eta G H I F x y z")
# x=a/o, y=d_*/n, z=d_*/o.  The first four symbols stand for
# the differences a-c, d_*-b, n-u, o-v, not the original eigenvalues.
# Scalar matrix summands cancel from the four commutators.
p, q = diag(1, 1).columnspace()
A = p * (A0 * p + S * q).T
B = B0 * q * q.T
C = C0 * p * p.T
D = q * (D0 * q + T0 * p).T
g = G * B0 * p * q.T
h = H * q * q.T
i = I * p * (D0 * q + T0 * p).T
f = F * C0 * A
j, m, k, l = -x * i, -y * g, -z * h.T, -(x * y / z) * f.T
blocks = {
    t: [
        Matrix(2, 2, lambda r, c: symbols(t + str(a) + str(r + 1) + str(c + 1)))
        for a in (1, 2)
    ]
    for t in "XYZT"
}
X, Y, Z, T = blocks.values()
eq = {}
for r, s, t in product(range(2), repeat=3):
    u, v, w = [(p, q)[n] for n in (r, s, t)]
    for b, mat in enumerate(
        (
            u.T * ((A * Z[s] - Z[s] * A) * w + j * T[t] * v) - w.T * l * Y[r] * v,
            u.T * ((C * T[t] - T[t] * C) * v + g * Z[s] * w) - v.T * f * X[r] * w,
            v.T * (X[r] * B - B * X[r]) * w + u.T * (Y[s] * m * w - T[t] * k * v),
            u.T * (Y[s] * D - D * Y[s]) * w + v.T * (X[r] * i * w - Z[t] * h * u),
        ),
        1,
    ):
        eq[1000 * b + 100 * r + 10 * s + t + 111] = mat[0]

rows = Matrix(
    [
        eq[r]
        for r in (
            3112,
            3212,
            4112,
            4122,
            2111,
            1211,
            1221,
            3121,
            2112,
            1121,
            3221,
            4221,
        )
    ]
)
cols = symbols("Y111 Y121 Y112 Y212 Z121 Y211 Z221 T112 Z122 T122 X221 Y221")
M = rows.jacobian(cols)
assert M.is_lower
assert tuple(M.diagonal()) == (
    -G * B0 * y,
    -G * B0 * y,
    D0,
    D0,
    G * B0,
    F * A0 * C0 * x * y / z,
    -A0,
    H * z,
    G * B0,
    -I * D0 * x,
    -B0,
    -D0,
)
assert factor(M.det()) == F * G**4 * H * I * A0**2 * B0**5 * C0 * D0**4 * x**2 * y**3
# No unselected Z or T coordinate may enter the subsystem.
hidden = {c for t in "ZT" for m in blocks[t] for c in m}
assert rows.free_symbols & hidden == set(cols) & hidden
assert len(set(cols) & hidden) == 5
print(
    "PASS: unscaled triangular minor, 12 pivots, 5 hidden variables, XY dimension <= 9"
)
