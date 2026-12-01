"""Check the projected multiplication pencil exactly in characteristic zero."""
from sympy import Matrix, Poly, Rational, expand, factor, interpolate, symbols

x, y, z, t = symbols("x y z t")
q = y**2 + x*y
base = (z-x)*(z-2*x)
line = z+3*x+2*y
kernel = x*base+y**2*z+2*x*y*z+3*x**2*y+5*x*y**2
forms = [
    x**2*base+y*z*(4*x**2+(2+t)*x*y+y**2)+3*x**2*y**2,
    q*z**2+y*z*(x**2+5*x*y+3*y**2)+x*y*(2*x*y+3*x**2),
    y*x**2*line,
    y*(z*(q+3*x**2)+4*x**3+3*x**2*y),
]


def columns(polynomials, degree):
    monomials = [(i, j, degree-i-j) for i in range(degree+1)
                 for j in range(degree-i+1)]
    polys = [Poly(f, x, y, z) for f in polynomials]
    return Matrix([[p.coeff_monomial(m) for p in polys] for m in monomials])


for form in forms:
    for point in [(1, 0, 1), (1, 0, 2), (0, 1, 0)]:
        assert form.subs(dict(zip((x, y, z), point))) == 0
    assert form.diff(x).subs({x: 0, y: 1, z: 0}) == 0
assert [expand(f).coeff(z, 2) for f in forms] == [x**2, q, 0, 0]
assert [expand(f/y).coeff(z, 1) for f in forms[2:]] == [x**2, q+3*x**2]
assert expand(kernel).coeff(z, 2) == x
for value in [1, 2]:
    assert kernel.subs({x: 1, y: 0, z: value}) == 0
assert kernel.subs({x: 0, y: 1, z: 0}) == 0
small = columns([f*u for f in forms for u in (x, y, z)]+[kernel*x*line], 5)
big = columns([f*k for f in forms for k in (kernel, x**2*y, x*y**2, x*y*z)], 7)
rows = [2, 3, 4, 8, 9, 11, 12, 13, 14, 15, 16, 17, 19]
minor = small[rows, :]
# Only three columns depend on t, all linearly, so four samples determine it.
assert [j for j in range(minor.cols) if minor[:, j].has(t)] == [0, 1, 2]
det = interpolate([(i, minor.subs(t, i).det()) for i in range(4)], t)
assert factor(det) == -12*t*(3*t+46)
for value, rank in [(0, 12), (Rational(-46, 3), 12), (1, 13)]:
    assert small.subs(t, value).rank() == rank
    assert big.subs(t, value).rank() == rank+3
print("Contracted-end multiplication: exact exceptional values 0, -46/3; ambient ranks 15, 15, 16.")
