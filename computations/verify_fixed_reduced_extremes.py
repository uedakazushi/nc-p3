"""Cross-check fixed_reduced_extremes over Q by coefficient identities."""
from itertools import permutations
from sympy import Matrix, Poly, diag, expand, groebner, symbols

assert __debug__
x, y, z, t, a, b, c = symbols("x y z t a b c")
p = Matrix([x, y, z])


def integrate_net(net, candidates):
    # Each row is a quadratic combination. All nine coefficients are free.
    coeff = Matrix(3, 3, symbols("r:9"))
    field = coeff * Matrix(net)
    jac = field.jacobian(p)
    equations = [u for f in jac - jac.T for u in Poly(f, x, y, z, t).coeffs()]
    system = Matrix(equations).jacobian(list(coeff))
    assert 9 - system.rank() == len(candidates)
    gradients = [Matrix([h.diff(u) for u in p]) for h in candidates]
    inputs = field.jacobian(list(coeff))
    for grad in gradients:
        rows = inputs.row_join(grad).tolist()
        data = Matrix([[f.diff(u).diff(v) for f in row]
                       for row in rows for u in (x, y, z, t) for v in (x, y, z, t)])
        assert data.rank() == 9
    # Independence of the displayed candidate gradients.
    assert Matrix([[f.diff(u).diff(v) for f in grad
                    for u in (x, y, z, t) for v in (x, y, z, t)]
                   for grad in gradients]).rank() == len(gradients)


integrate_net([y*z, x*z, x*y], [x*y*z])
integrate_net([y*y+t*z, t*x, x*y], [x*(y*y+t*z), t*x*x])
assert expand(Matrix([[0, -z-y, y], [z-y, -x, -x], [-y, x, 0]]).det()) == -3*x*y*y
s = symbols("s")
variables = (s, x, y, z, t)
# Use the full line ideal (y,t) and conic ideal (x,y^2+tz).
base = groebner([s*t, s*y, (1-s)*x, (1-s)*(y*y+t*z)], *variables)
intersection = [g.as_expr() for g in base.polys if not g.as_expr().has(s)]
assert groebner(intersection, x, y, z, t) == groebner([y*y+t*z, x*t, x*y], x, y, z, t)
print("PASS gradient spaces and conic-line intersection")


def field(A, v):
    X, Y, Z = v
    return A * Matrix([Y*Z, X*Z, X*Y])


A = Matrix([[b-c, c, -b], [-c, c-a, a], [b, -a, a-b]])
assert field(A, p).jacobian(p).trace() == 0
assert A.adjugate().expand() == Matrix([[a*b+a*c-b*c, a*b-a*c+b*c, -a*b+a*c+b*c]]*3)
w = Matrix([a-b-c, -a+b-c, -a-b+c, a+b+c])
frame = Matrix([[1, 0, 0, -1], [0, 1, 0, -1], [0, 0, 1, -1]])
for perm in permutations(range(4)):
    g = frame[:, list(perm[:3])]
    assert g * frame == frame[:, list(perm)]
    target = g.det() * w[[perm.index(i) for i in range(4)], :]
    new = [(target[i] + target[3])/2 for i in range(3)]
    transformed = A.xreplace(dict(zip((a, b, c), new)))
    assert (g*field(A, g.inv()*p) - field(transformed, p)).expand().is_zero_matrix
D = diag(t, t, 1)
limit = (D * A.subs(b, a) * D).diff(t).subs(t, 0)
assert limit == Matrix([[0, 0, -a], [0, 0, a], [a, -a, 0]])
print("PASS 24 frame permutations and four-to-three specialization")
