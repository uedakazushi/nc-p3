"""Three collinear sections and the primitive rank seventeen lattice."""

from sympy import Matrix, Poly, Rational, ZZ, expand, symbols
from sympy.matrices.normalforms import smith_normal_form

T, B, X = symbols("t b x")
K = Rational(64, 169)**3
A = -27 + 36*T - 8*T**2
L = T**3*(T-1)


def line(x):
    """Second coordinate divided by a square root of minus twenty seven."""
    return (1-2*T/3)*x + 8*T**3/27 + K*T**6/216


def verify_sections():
    x = T**2*(-3*B**2*T**2/16 + B*T - 3*B/2 - Rational(4, 3))
    relation = Poly(27*B**3+8*K, B)
    assert relation.eval(-Rational(128, 507)) == 0
    assert relation.gcd(Poly(x.subs(T, 1), B)).is_one
    assert relation.gcd(Poly(expand(x).coeff(T, 2), B)).is_one
    assert relation.gcd(Poly(expand(x).coeff(T, 4), B)).is_one
    # Norm of X-x under multiplication of b by a cube root of unity.
    v = Poly(X-x, B)
    a, b, c = v.all_coeffs()
    d = -8*K/27
    norm = c**3 + d*b**3 + d**2*a**3 - 3*d*a*b*c
    assert expand(norm - (X**3+A*X**2+16*L*X-K*L**2+27*line(X)**2)) == 0


def gram():
    """F, O, A1, A5, E6, Q, R1, R2 in that order."""
    m = -2*Matrix.eye(17)
    m[0, 0] = 0

    def meet(i, j, count=1):
        m[i, j] = m[j, i] = count

    for j in [1, 14, 15, 16]:
        meet(0, j)
    for j in list(range(3, 7)) + list(range(8, 12)):
        meet(j, j+1)
    meet(10, 13)
    for j in [2, 5, 8, 15, 16]:
        meet(14, j)
    for j in (15, 16):
        meet(4, j)
    meet(15, 16, 2)
    return m


def invariants():
    m = gram()
    heights = m[14:, :14]*m[:14, :14].inv()*m[:14, 14:] - m[14:, 14:]
    smith = smith_normal_form(m, domain=ZZ)
    group = [abs(e) for e in smith.diagonal() if abs(e) != 1]
    indices = [2, 15, 16]
    dual = m.inv()
    for i, n in zip(indices, (8, 4, 4)):
        assert all(x.is_Integer for x in n*dual[:, i])
    return m.det(), heights, group, 8*dual.extract(indices, indices)


if __name__ == "__main__":
    verify_sections()
    det, height, group, form = invariants()
    print("determinant", det, "heights", height)
    print("Smith factors", group, "dual matrix times eight", form)
