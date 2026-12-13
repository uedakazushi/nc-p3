"""Exact QQ row reductions for the eight ternary symmetric pencils.

Run with python3 computations/verify_veronese_scalar_pencils.py (SymPy).
The variables are independent. The tests concern entire linear solution spaces,
not a specialization of parameters in a pencil.
"""
import sympy as s

x, y, z = xyz = s.symbols("x y z")
A, B, C, H = pars = s.symbols("A B C H")
X = s.Matrix(xyz)


def monomials(d):
    return [x**i*y**j*z**(d-i-j) for i in range(d+1) for j in range(d+1-i)]


def coeff(forms):
    return s.Matrix([v for f in forms for v in s.Poly(f, *xyz).coeffs()])


def symdiff(D):
    J = D.jacobian(X)
    return J + J.T


def conditions(D, key):
    S = symdiff(D)
    a, b, c = (S[i, i]/2 for i in range(3))
    d, e = S[0, 1], S[0, 2]
    return [X.dot(D), *{
        "diag": (a-b, a-c), "J2": (a+c, d+c), "J3": (e+b, d),
        "split": (a, b-c), "J21": (a, d+c),
        "two": (a, b), "dual": (a, d), "common": (d, e)
    }[key]]


u = s.symbols("u:45")
generic = s.Matrix(3, 15, u)*s.Matrix(monomials(4))
spaces = {}
for name, dim in zip(("diag", "J2", "J3", "split", "J21", "two", "dual", "common"),
                     (4, 4, 4, 6, 6, 8, 8, 4)):
    rows = coeff(conditions(generic, name)).jacobian(u)
    kernel = s.Matrix.hstack(*rows.nullspace())
    assert kernel.cols == dim
    spaces[name] = generic.jacobian(u)*kernel*s.Matrix(u[:dim])
    print(name, dim)


def basis(name, variables, D):
    D = s.Matrix(D)
    assert all(s.expand(v) == 0 for v in conditions(D, name))
    assert coeff(D).jacobian(variables).rank() == len(variables)
    assert len(variables) == len(spaces[name].free_symbols.intersection(u))
    return symdiff(D)


def euler_row(first, last):
    return [first, s.cancel(-(x*first+z*last)/y), last]


S = basis("diag", pars, [
    -y*z*(C*z**2+B*y**2+H*x**2),
    x*z*(A*x**2+C*z**2-H*y**2+H*z**2),
    -x*y*(A*x**2-B*y**2-H*x**2-H*y**2+H*z**2)])
assert all(s.expand(S[i, i]+4*H*x*y*z) == 0 for i in range(3))

S = basis("J2", pars, euler_row(
    -y*z*(C*z**2+B*y**2+H*x*y),
    -y**2*(A*y**2+(2*B-H)*x*y-H*z**2/2)))
assert s.expand(S[0, 0]+2*H*y**2*z) == 0
assert s.expand(S[0, 2]+y*(3*C*z**2+(3*B-H)*y**2+H*x*y)) == 0
assert s.expand(S[1, 1].subs(y, 0)-H*z*(2*x**2-z**2)) == 0

S = basis("J3", pars, euler_row(
    -z**2*(C*z**2+B*y*z+H*x*z+H*y**2/2),
    -A*y*z**3+C*x*z**3-3*C*y**2*z**2-3*B*y**3*z/2
    +H*(x**2*z**2-x*y**2*z/2-y**4/2)))
assert s.expand(S[0, 0]+2*H*z**3) == 0
assert s.expand(S[0, 2]+z*(3*C*z**2+3*B*y*z+H*x*z+3*H*y**2/2)) == 0
assert s.expand((S[1, 2]-H*(x*y*z-3*y**3/2)).subs(z, z*y**2)).expand().as_poly(y).terms()[-1][0][0] >= 4

for key in ("split", "J21"):
    S = symdiff(spaces[key])
    if key == "split":
        for v in (S[1, 1], S[1, 2]):
            assert all(m[0] == 1 for m in s.Poly(v, *xyz).monoms())
    else:
        for v in (S[0, 1], S[0, 2]):
            assert not s.expand(v).has(x)


def binary(v, params):
    return sum(p*v**i*z**(3-i) for i, p in enumerate(params))


Q = binary(y, u[:4])
P = binary(x, u[4:8])
basis("common", u[:4], [0, z*Q, -y*Q])
basis("two", u[:8], [-z*Q, z*P, x*Q-y*P])
W = binary(y, u[4:8])+x*Q.diff(y)
S = basis("dual", u[:8], [-z*Q, z*W, x*Q-y*W])
assert s.expand(S[0, 2]+3*Q) == 0
print("PASS over QQ")
