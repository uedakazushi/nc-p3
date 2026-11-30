"""Coefficient tests for rank-one lines meeting a genus-two conductor ribbon."""

import sympy as sp


def equal(left, right):
    assert sp.expand(left-right) == 0


def column(*entries):
    return sp.Matrix(entries)


G = sp.Matrix([[sp.Symbol("a"), sp.Symbol("b")], [sp.Symbol("b"), sp.Symbol("c")]])
V = column(*sp.symbols("u v"))
A = column(*sp.symbols("s t"))
H = column(*sp.symbols("h j"))
z, k, b2, c2, cx, ch = sp.symbols("z k B2 C2 Cx Ch")


def polar(left, right):
    return (left.T*G*right)[0]


def wedge(left, right):
    return sp.det(sp.Matrix.hstack(left, right))


def principal(U, axis, mixed, cross, normal):
    return polar(U, U)*(polar(axis, axis)+cross+normal) - (-polar(U, axis)+mixed)**2


axis = A+z*H
actual = principal(z*V, axis, z**2*b2, z*(cx+z*ch), z**2*c2)
expected = (z**2*G.det()*wedge(V, axis)**2
            + z**3*(polar(V, V)*(cx+z*ch)+2*polar(V, axis)*b2)
            + z**4*(polar(V, V)*c2-b2**2))
equal(actual, expected)
aligned = sp.expand(actual.subs(dict(zip(V, A)), simultaneous=True))
equal(aligned.coeff(z, 2), 0)
equal(aligned.coeff(z, 3), polar(A, A)*(cx+2*b2))
d = column(*sp.symbols("d1 d2"))
square = dict(zip((G[0, 0], G[0, 1], G[1, 1]), (d[0]**2, d[0]*d[1], d[1]**2)))
equal(sp.expand(actual.subs(square)).coeff(z, 3), d.dot(V)*(d.dot(V)*cx+2*d.dot(A)*b2))

# Two skew lines project isomorphically to the normal plane. A binary quadratic
# restricts to a square precisely when its discriminant already vanishes.
change = sp.Matrix(2, 2, sp.symbols("m0:4"))
equal((change.T*G*change).det(), change.det()**2*G.det())
print("PASS: normal Gram term, cubic alignment, square case, skew-line determinant change")
