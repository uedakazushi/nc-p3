#!/usr/bin/env python3
"""Check rational identities for the all-zero, one-invariant-plane orbit."""

from sympy import Matrix, cancel, symbols


def one_plane_coefficients(x, y, z, sign):
    lam = [1, 1, x**2, y**2, z**2]
    b = [1, x, x*y, y*z, sign*z]
    a = [lam[i] - b[i] for i in range(5)]
    c = [lam[(i + 1) % 5] - b[i] for i in range(5)]
    k = [cancel(b[i] * b[(i - 1) % 5] / b[(i + 2) % 5] - lam[i]) for i in range(5)]
    return a, c, k


def check_identity(actual, expected):
    assert cancel(actual - expected) == 0


def check_full_support(x, y, z):
    H, X = symbols("H X")
    for sign in (1, -1):
        a, c, k = one_plane_coefficients(x, y, z, sign)
        t1 = k[1] / a[1]
        t3 = c[4] / k[0]
        matrices = [Matrix([[k[i], -c[i - 1]], [a[i], 0]]) for i in (2, 4)]
        product = matrices[1] * matrices[0]
        slope, constant = t1 * t3 * product[0, :] - Matrix([[0, a[2] * a[4]]])
        Y = (k[2] * X - c[1] * H) / a[2]
        D = 1 / (t1 * t3)
        source_sum = D*H + D*X + X/t3 + Y/t3 + Y
        if sign == -1:
            check_identity(slope, 2*x**2*y*(x+z)*(x-y*z)*(z+1) / ((x-1)*(x*y+z)))
            check_identity(cancel(source_sum.diff(X)).subs(z, -x), -2 / (y+1))
        else:
            check_identity(k[3] - a[3]*t3 - c[2]/t1,
                           -x*y**2*z*(x-1)*(y-1)*(y+1)*(z-1) / ((x-y*z)*(x*y-z)))
            check_identity(cancel(constant).subs(y, 1), -2*x*z*(x-1)*(z-1))


def check_four_support(x, z):
    T, p = symbols("T p")
    a, c, k = one_plane_coefficients(x, -1, z, 1)
    t1 = k[1] / a[1]
    t3 = c[4] / k[0]
    boundary = [1/t1, k[2]/a[2], t3*k[2]/a[2]]
    r = -(z*T+x**2) / (x*(x+1))
    position_rhs = 1 + z*T + (1+x)*r
    s = -p-1-r
    check_identity(-x*r/T - z**2*r - z*(z+1),
                   (x-z*T)*(x**2-z**2*T) / (T*x*(x+1)))
    check_identity(position_rhs, (x-1)*(z*T-x)/x)
    solved_p = position_rhs / (T-1)
    for actual, expected in zip([solved_p, r, s.subs(p, solved_p)], boundary):
        check_identity(actual.subs(T, x**2/z**2), expected)
    check_identity(position_rhs.subs(T, 1), (x-1)*(z-x)/x)
    special = {T: 1, z: x}
    check_identity(r.subs(special, simultaneous=True), -1)
    p3 = (x*z-1)*r - (1+z)*s - (1+x)*p*r
    check_identity(p3.subs(special, simultaneous=True), (x+1)*(2*p-x+1))
    for actual, expected in zip(boundary, [(x-1)/2, -1, -(x-1)/2]):
        check_identity(actual.subs(z, x), expected)


if __name__ == "__main__":
    x, y, z = symbols("x y z")
    check_full_support(x, y, z)
    check_four_support(x, z)
    print("Verified the one-plane all-zero ratio and boundary identities.")
