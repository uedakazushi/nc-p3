"""Binary interpolation and the two rank profiles in the three-mark case."""
from sympy import Matrix, diag, factor, symbols


s, t, a, b, c, d = symbols("s t a b c d")
coefficients = Matrix([[a, b, 0], [c, a+d, b], [0, c, d]])
assert factor(coefficients.det()) == (a+d)*(a*d-b*c)
A = Matrix([[a, b], [c, -a]])
assert A*A == (-A.det())*Matrix.eye(2)

# The three interpolation forms correspond to [1:0], [0:1], [1:1].
lagrange = diag(s*(s-t), t*(t-s), s*t)
assert factor(lagrange.det()) == -s**2*t**2*(s-t)**2
for p in [(1, 0), (0, 1), (1, 1)]:
    assert lagrange.subs({s:p[0], t:p[1]}).rank() == 1

# In a q-pivot basis the stationary value lies in the lower two-space.
m = Matrix([t, s, t+s])
F = s*(s-t)
for D in [Matrix([0, 1, 1])*Matrix([[0, 1, 1]]), diag(0, -1, 1)]:
    N = m*m.T+F*D
    assert N.rank() == 1+D.rank()
y, r = symbols("y r")
plane_m = Matrix([y, s, t, y+t])
assert factor((plane_m*plane_m.T + y*r*diag(0, 1, 1, 1)).det()) == r**3*y**5
print("Three-mark polar ranks, trace involution, interpolation divisor and quintuple plane verified")
