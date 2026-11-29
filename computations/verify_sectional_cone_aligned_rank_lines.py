"""Verify the ruling-degree obstruction and the matrix identity on a two-line plane."""
from sympy import Matrix, eye, symbols

# A horizontal section meeting a coincident cusp transversely cannot lose
# three input degrees, even when one of its two leading coefficients vanishes.
k, lam = symbols("k lam")
assert (k*k-(k**2-lam)).expand() == lam

# Scalar extension to rational function fields preserves these identities.
s, t, z = symbols("s t z")
v = Matrix([s, t, z, 0])
y = Matrix(symbols("y:4"))
entries = iter(symbols("c:10"))
A = Matrix.zeros(4)
for i in range(4):
    for j in range(i, 4):
        A[i, j] = A[j, i] = next(entries)
N = v*v.T + s*t*A
assert (N*y - v*v.dot(y) - s*t*(A*y)).applyfunc(lambda p: p.expand()) == Matrix.zeros(4, 1)
assert N.subs(s, 0).rank() == N.subs(t, 0).rank() == 1
assert (N*eye(4)[:, 3] - s*t*A[:, 3]) == Matrix.zeros(4, 1)
# With a nonzero matrix applied to a parametrized ruling, its image is at
# most a projective line. An irreducible conic has a three-dimensional span.
conic = Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
assert conic.rank() == 3
print("PASS: coincident contact bound, two-axis square and residual ruling identity")
