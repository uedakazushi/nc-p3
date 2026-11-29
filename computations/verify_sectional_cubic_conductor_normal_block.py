"""Verify the low-degree symmetric syzygy by homogeneous coefficient linear algebra."""
from sympy import Matrix, Poly, symbols

s, t, v = symbols("s t v")
f, g = s**2+t**2, s*t
for degree in range(5):
    entries = []
    for row in "abc":
        coeff = symbols(f"{row}0:{degree+1}")
        entries.append(sum(c*s**(degree-i)*t**i for i, c in enumerate(coeff)))
    a, b, c = entries
    variables = sorted(set.union(*(entry.free_symbols for entry in entries)) - {s, t}, key=str)
    equations = Poly(a*f+b*g, s, t).coeffs()+Poly(b*f+c*g, s, t).coeffs()
    assert len(Matrix(equations).jacobian(variables).nullspace()) == int(degree == 4)
a, b, c, d = symbols("a b c d")
block = Matrix([[v*a, v*b], [v*b, c+v*d]])
assert block.det().diff(v).subs(v, 0) == a*c
print("PASS: symmetric annihilator first occurs in degree four; junction derivative checked")
