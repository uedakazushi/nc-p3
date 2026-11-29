"""Verify the column syzygy and the interpolation used at the two-line junction."""
from sympy import Matrix, diag, factor, symbols

x, y, z = symbols("x y z")
a = Matrix([x, y, z])
e = Matrix([1, 0, 0])
v = Matrix([0, 1, 0])
h = x*y + z**2
two_components = h*((a.dot(v))*e - (a.dot(e))*v)
assert a.dot(two_components).expand() == 0
assert two_components == Matrix([y*h, -x*h, 0])

# Three marked points (0,1,infinity) determine the entire matrix on the line.
# Use homogeneous coordinates to include infinity without a separate limit.
lagrange = [y*(y-x), x*y, x*(x-y)]
for i, point in enumerate(((0, 1), (1, 1), (1, 0))):
    values = [p.subs(dict(zip((x, y), point))) for p in lagrange]
    assert values == [int(j == i) for j in range(3)]
assert factor(diag(*lagrange).det()) == -x**2*y**2*(x-y)**2

# In the two-dimensional output span a fourth simple root is possible.
# Compute the four-root case directly using arbitrary distinct weights.
weights = (1, 4, 2)
vectors = [Matrix([1, 0]), Matrix([1, 1]), Matrix([0, 1])]
pencil = sum((p*w*u*u.T for p, w, u in zip(lagrange, weights, vectors)),
             Matrix.zeros(2))
assert factor(pencil.det()) == 2*x*y*(x-y)*(3*x-y)
print("PASS: column syzygy, rank-three interpolation, and four reduced rank-one points")
