"""Exact identities for the cubic ruling pencil at its polar planes."""

from sympy import Matrix, Poly, diag, eye, prod, simplify, symbols

r = symbols("r:3")
z, e = symbols("z e")
polynomial = Poly(prod(z-a for a in r), z)
_, c2, c1, c0 = polynomial.all_coeffs()
J = Matrix([[0, 1, 0], [0, 0, 1], [-c0, -c1, -c2]])
M = Matrix([[a**i for a in r] for i in range(3)])
assert (J*M - M*diag(*r)).applyfunc(simplify) == Matrix.zeros(3)

# Clear the Vandermonde denominator of the symmetric form.
dual = M.adjugate()
K = dual.T * diag(*symbols("d:3")) * dual
assert (K*J - J.T*K).applyfunc(lambda v: v.expand()) == Matrix.zeros(3)

def first_jet(polynomial):
    return Poly(polynomial, e).rem(Poly(e**2, e)).as_expr().expand()

a, b, c, t = symbols("a b c t")
f = (z-a)*(z-b)*(z-c)
lift = a + e/((a-b)*(a-c))
assert simplify(first_jet(f.subs(z, lift)-e)) == 0
for index in (2, 3):
    assert first_jet((e*t)**index-e) == -e
assert (J-z*eye(3))[:2, 1:].det() == 1
print("PASS: self-adjoint cubic companion, cyclic kernel and simple/ramified first jets")
