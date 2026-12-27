"""Point involutions for both exceptional lifts in Q_{4,2}, over Q(i)[Z,1/Z]."""
import sympy as s

from verify_negative_shift_planes import A, B, C, J, X, Y, Z, a, z


def check():
    assert A[1]*A[0] == X*s.eye(4)
    assert B[1]*B[0] == Y/z*J
    F = [m.subs(a, -Z**2) for m in C]
    K = s.diag(1, -1, 1, -1)
    assert F[0] == s.diag(1, -s.I*Z**2, Z, -s.I/Z)
    for U in (s.eye(4), K):
        P = U*F[1]*U*F[0]
        assert P**2 == -J and P*J == J*P
        assert all(P[j ^ 1, j] != 0 for j in range(4))
    # First edge evaluated at x, with the second letter read in the
    # ordinary basis.  A second evaluation at the signed cofactor vector
    # uses only polynomial identities after inverting Z.
    x = s.symbols('x:4')
    u, v, w, t = x
    p, q, r, h, b = -Z**2, 1, Z**4, Z**2, -Z**4
    M = s.Matrix([[p*u, r*v, w, -b*t], [q*u, h*v, -w, t],
                  [-q*v, -p*u, t, -w], [-h*v, -r*u, -b*t, w],
                  [w, b*t, u, v], [t, w, v, u]])
    D = p*h-q*r
    H = (p-h)*D
    L, T = -(q+h)*(r+h), (r+h*b)*(q*b+h)
    N, O = -(p+q)*(p+r), (p+q*b)*(p*b+r)
    assert H == 4*Z**6
    assert s.factor(L*O-T*N) == 8*Z**10*(Z**4+1)

    def reduce_y(poly):
        for g, l, m in ((u, L, T), (v, N, O)):
            poly = s.rem(poly, g**2-(l*w**2+m*t**2)/H, g)
        return s.expand(poly)

    for U in (s.eye(4), K):
        G = M*(U*F[0]).inv().T
        y = s.Matrix([(-1)**j*G[:3, [l for l in range(4) if l != j]].det()
                      for j in range(4)])
        assert reduce_y(y[0]).coeff(u*w*t) == -(Z**4+1)
        rev = G.subs(dict(zip(x, y)), simultaneous=True)*s.Matrix(x)
        assert all(reduce_y(g) == 0 for g in rev)
    print("QQ(i)[Z,1/Z]: A,B,C,KC powers, two nonzero cofactor tests, 12 reversed equations")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check()
