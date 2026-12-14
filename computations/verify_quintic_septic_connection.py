"""A genus-two component of degree five, over QQ[a,b,c,d,e,t] with ae nonzero."""

from itertools import product, combinations
from sympy import (
    Matrix,
    SparseMatrix,
    cancel,
    zeros,
    eye,
    symbols,
    kronecker_product,
    groebner,
    expand,
)

assert __debug__
from verify_genus_two_quintic_ruling import equations

a, b, c, d, e = symbols("a b c d e")
f = [a, b, c, d, e]
D = {}
i = 0
for j in range(4):
    eq = equations(j) + [
        [((u, v), 1) for u, v in product(range(3), repeat=2) if u + v == k]
        + [((3, 3), f[k] * (-1 if j == 3 else 1))]
        for k in range(5)
    ]
    for z in eq:
        for h in range(16):
            for (u, v), p in z:
                D[
                    i,
                    ((u * 4 + v) * 16 + h) // (4**j)
                    + (((u * 4 + v) * 16 + h) % (4**j)) * 4 ** (4 - j),
                ] = p
            i += 1
M = SparseMatrix(i, 256, D)

# The dilation x -> s*x degenerates to constant F with the same nonzero a.
assert M.subs({a: 1, b: 0, c: 0, d: 0, e: 0}).to_DM().rank() == 254
t = symbols("t")
B = M.to_DM().to_field().nullspace().to_Matrix()
N = (Matrix([[0, 1], [a, 0]]) * B[:, [2, 22]].inv() * B).applyfunc(cancel)
assert all(z.is_polynomial(*f) for z in N)
assert (M * N.T).applyfunc(expand).is_zero_matrix
assert Matrix(16, 16, N[0, :]).rank() == 4
W = N[1, :] + t * N[0, :]


def cut(j):
    return Matrix(
        16, 16, [W[i // (4**j) + (i % (4**j)) * 4 ** (4 - j)] for i in range(256)]
    )


J = [0, 1, 2, 3, 5, 6, 7]
assert (
    expand(cut(0).extract(J, J).det(method="domain-ge") - a**2 * t * (a * e - t**2))
    == 0
)
assert cut(0).subs(t, 0)[8:12, :].to_DM().to_field().rank() == 2
print("PASS: two polynomial solutions, seventh minor and zero-parameter obstruction")

# In odd position the three common letters are 1,2,3, in even position 0,1,3.
R = []
for j in range(4):
    A = cut(j).subs(e, t**2 / a)
    X = [0, 1, 3]
    Y = [1, 2, 3]
    if j % 2:
        X, Y = Y, X
    C = zeros(16, 3)
    for k, (u, v) in enumerate(combinations(range(3), 2)):
        C[4 * X[u] + Y[v], k] = -1 if j == 3 and Y[v] == 3 else 1
        C[4 * X[v] + Y[u], k] = -1
    assert A.row_join(C).to_DM().to_field().rank() == 6
    E = A.subs({a: 1, t: 1, b: 0, c: 3, d: 0})
    assert E.rank() == 6
    R.append(E.T.rref()[0][:6, :])
    vals = [W[i // (4**j) + (i % (4**j)) * 4 ** (4 - j)] for i in range(256)]
    assert Matrix(4, 64, vals).subs({a: 1, t: 1, b: 0, c: 3, d: 0, e: 1}).rank() == 4
print("PASS: both cuts and coherent three commuting letters on the hypersurface")


def perm(s):
    return [4 * s[i] + s[j] for i, j in product(range(4), repeat=2)]


flip = perm([2, 1, 0, 3])
assert R[0][:, flip].col_join(R[1]).rank() == 6
assert R[0] == R[2]
assert (
    R[3].col_join(R[1] * kronecker_product(eye(4), Matrix.diag(1, 1, 1, -1))).rank()
    == 6
)
x = Matrix([symbols("x:4")])
for U in [kronecker_product(x, eye(4)), kronecker_product(eye(4), x)]:
    A = U * R[0].T
    polys = [
        A.extract(u, l).det()
        for u in combinations(range(4), 3)
        for l in combinations(range(6), 3)
    ]
    for z in x:
        assert list(groebner([p.subs(z, 1) for p in polys], *list(x))) == [1]
S = [Matrix.hstack(*r.nullspace()).T for r in R]
for i in range(4):
    for n, rank in [(3, 60), (4, 255)]:
        H = Matrix.vstack(
            *(
                kronecker_product(eye(4**k), S[(i + k) % 4], eye(4 ** (n - 2 - k)))
                for k in range(n - 1)
            )
        )
        assert H.to_DM().rank() == rank
print("PASS: period-one anchor, all fibers, full supports and dual dimensions 4,1")

# First three edges of the ordered septic presentation. Common letters u,v,h.
m = t / a
mixed = zeros(16, 6)
for j, (i, k) in enumerate(combinations(range(3), 2)):
    mixed[4*i+k, j], mixed[4*k+i, j] = 1, -1
mixed[15, 3], mixed[1, 3] = 1, -1
mixed[12, 4], mixed[7, 4], mixed[0, 4], mixed[5, 4] = m, 1, -1, -m
mixed[13, 5], mixed[3, 5], mixed[10, 5] = t*t/a, a, -1
mixed[0, 5], mixed[1, 5], mixed[5, 5] = b, c, d
assert mixed.to_DM().to_field().rank() == 6
for j in range(3):
    xx, yy = [0, 1, 3, 2], [1, 2, 3, 0]
    if j % 2:
        xx, yy = yy, xx
    edge = cut(j).subs(e, t**2/a)[[4*u+v for u in xx for v in yy], :]
    rows = [4*v+u for u, v in product(range(4), repeat=2)]
    test = mixed[rows, :] if j % 2 else mixed
    assert edge.row_join(test).to_DM().to_field().rank() == 6
print("PASS: three alternating edges in the septic closure over QQ(a,b,c,d,t)")
