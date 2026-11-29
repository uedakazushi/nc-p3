"""Exact leading forms at the unmarked junction and the ruling degree budget."""
from sympy import Matrix, Poly, symbols

s, t, h = symbols("s t h")
gamma, de, db, dc = symbols("gamma de db dc")
a, b, c, u, v, k = symbols("a b c u v k")
# Scale both local parameters by h. Only the lowest terms are displayed;
# a,b,c are the three units in the proof.
N = Matrix([
    [s*t*gamma, s*t*de, s*t*db, s*t*dc],
    [s*t*de, a, t*u, s*v],
    [s*t*db, t*u, t*b, s*t*k],
    [s*t*dc, s*v, s*t*k, s*c],
])
det = N.det(method="domain-ge")
scaled = Poly(det.subs({s: h*s, t: h*t}), h)
assert scaled.nth(4).expand() == (a*b*c*gamma*s**2*t**2).expand()
assert (scaled.nth(5).subs(gamma, 0) +
        (s*t)**2*a*(s*c*db**2 + t*b*dc**2)).expand() == 0
assert (scaled.nth(6).subs({gamma: 0, db: 0, dc: 0}) +
        (s*t)**3*b*c*de**2).expand() == 0
assert scaled.degree() <= 8

# Pull back the vertical quadratic on the cuspidal base cubic
# (1:s^2:s^3), choosing the remaining base point s=r != 0.
r = symbols("r")
line_through_residual = s**3-r*s**2
assert Poly(line_through_residual*s**3, s).nth(5) == -r
# Removing the base of order two leaves the exceptional line three times.
assert Poly((line_through_residual*s**3/s**2).expand(), s).nth(3) == -r
print("PASS: junction orders four through six and cuspidal vertical contact")

# In a parameter along a transverse branch, a first-order column in a
# fixed direction must belong to the image of the limiting rank-one matrix.
i, j, l, m = symbols("i j l m")
omega = Matrix([1, i, j, 0])
tangent = Matrix([k, l, m, 1])
image = omega*omega.T*tangent
assert (image - omega*(k+i*l+j*m)).applyfunc(lambda entry: entry.expand()).is_zero_matrix
other = Matrix([1, i+1, j, 0])
assert Matrix.hstack(omega, other)[:2, :].det() == 1
print("PASS: the two distinct rank-one images have no common nonzero vector")
