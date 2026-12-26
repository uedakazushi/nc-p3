"""Certificates for the elliptic K3 from the projection exchange quotient."""

from sympy import Matrix, Poly, Rational, discriminant, expand, symbols

R, X = symbols("r x")
HALF = Rational(13, 2)
KAPPA = 4096 / HALF**6
A = 1 + 20*R - 8*R**2
L = R*(1 + R)**3


def matrix(a):
    """The map sends the squared coordinate on one axis to the next."""
    return Matrix([[a*a, -a*a*(a*a + 4)], [1, -a*a]])


def verify_quotient():
    a, b, c, h = symbols("a b c h")
    m = matrix(c)*matrix(b)*matrix(a)
    for z in a, b, c:
        assert (matrix(z)**2 + 4*z*z*Matrix.eye(2)).applyfunc(expand).is_zero_matrix
    assert expand(m.det() - 64*(a*b*c)**2) == 0
    delta = (a-b)*(a-c)*(b-c)
    pairs = (a+b)*(a+c)*(b+c)
    assert expand(m.trace()**2 - (delta*pairs)**2) == 0
    ell = a+b+c
    assert expand(pairs - (ell*(a*b+a*c+b*c)-a*b*c)) == 0
    ell = HALF
    s, t = (R+1)*h/ell, R*h
    d = ell**2*s*s - 4*s**3 - 4*ell**3*t - 27*t*t + 18*ell*s*t
    slope = -4*(R+1)**3/ell**3
    v = slope*h
    assert expand(slope**2*(d-256*R**2) - cubic(v)) == 0


def cubic(x):
    return x**3 + A*x**2 + 16*L*x - KAPPA*L**2


def residual():
    return Poly(256*A**2 - 16384*L + 4*KAPPA*A**3
                - 27*KAPPA**2*L**2 - 288*KAPPA*A*L, R)


def modulo_residual(p):
    """Reduce the octic to a monic polynomial at a good leading coefficient."""
    coeffs = residual().all_coeffs()
    nums = [int(c.p)*pow(int(c.q), -1, p) % p for c in coeffs]
    if not nums[0]:
        raise ValueError("leading coefficient vanishes")
    return Poly.from_list(nums, gens=R, modulus=p).monic()


def verify_fibers():
    assert expand(discriminant(cubic(X), X) - L**2*residual().as_expr()) == 0
    d = modulo_residual(7)
    assert d.all_coeffs() == [1, -1, -2, -2, -1, 2, -3, 3, 1]
    certificate = Poly(2*R**7 + 3*R**6 - R**5 - 3*R**4 + R**3 - R**2,
                       R, modulus=7)
    assert (certificate*d.diff()).rem(d).is_one
    assert d.eval(0) == d.eval(-1) == 1
    assert all(A.subs(R, i) != 0 for i in [0, -1])
    delta = Poly(discriminant(cubic(X), X), R)
    orders = [4*i-Poly(f, R).degree() for i, f in
              [(1, A), (2, 16*L), (3, -KAPPA*L**2), (6, delta.as_expr())]]
    assert orders == [2, 4, 4, 8]
    return orders


def root_matrix(n, edges):
    mat = 2*Matrix.eye(n)
    for i, j in edges:
        mat[i, j] = mat[j, i] = -1
    return mat


def height_and_discriminant():
    a1 = root_matrix(1, [])
    a5 = root_matrix(5, [(i, i+1) for i in range(4)])
    e6 = root_matrix(6, [(i, i+1) for i in range(4)]+[(2, 5)])
    assert expand(cubic(0)+KAPPA*L**2) == 0
    assert all(64/A.subs(R, u) + KAPPA != 0 for u in [0, -1])
    height = 4-a1.inv()[0, 0]-a5.inv()[2, 2]-e6.inv()[0, 0]
    return height, a1.det()*a5.det()*e6.det()*height


if __name__ == "__main__":
    verify_quotient()
    print("orders at infinity", verify_fibers())
    print("height, determinant magnitude", height_and_discriminant())
