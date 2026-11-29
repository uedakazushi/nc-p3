"""Intersection data for cubic rulings and exact rank tests for conic fibers."""

from sympy import Matrix, diag, symbols

h, e = Matrix([1, 0]), Matrix([0, 1])
pairing = diag(1, -1)
H, L, K = 3*h-e, 2*h, -3*h+e


def meet(X, Y):
    return X.dot(pairing*Y)


assert (meet(H, H), meet(H, L), meet(L, L)) == (8, 6, 4)
assert 2*L-K-2*H == h+e and meet(h+e, e) == -1
assert [j for j in range(7) if 8 <= 6*j-j*j and 6-2*j >= 0] == [2, 3]
p, q, r, t = symbols("p q r t")
fiber = Matrix([[-2*p, -q, 0], [-q, -2*r, 0], [0, 0, 2]])
assert fiber.det().expand() == 2*(4*p*r-q**2)
assert (4*(t*p)*(t*r)-(t*q)**2).expand().coeff(t, 1) == 0
for b, maximum in [(1, 9), (2, 12)]:
    discriminant_degree = 2*(2*b-2)
    assert 2*b + (2*b-4) == discriminant_degree
    assert 3*(4-b) + 3*discriminant_degree//2 == maximum < 17
print("PASS: exceptional conductor degree, ruling degrees, conic discriminant and both mark bounds")
