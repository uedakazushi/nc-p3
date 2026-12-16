"""Quadric family of twisted cubics. Polynomial identities over QQ and independent samples."""
from itertools import permutations

from flint import nmod_mat
from sympy import Matrix, Poly, expand, symbols

from finite_rank_recognition import recognize
from verify_twisted_cubic_residual import quadric


x, y, z, t = symbols("x y z t")
b, e, h, a, d, c, m, l = symbols("b e h a d c m l")
D = b*b - e*e + h*h
U, V, S, J = e+h, h-e, a+d, a-d
F = b*(x*y-z*t) + e*(x*z-y*t) + h*(x*t-y*z)


def cut(f, n):
    p = Poly(f, x, y, z, t)
    return Matrix(n*n, n*n, lambda i, j: p.coeff_monomial((*divmod(i, n), *divmod(j, n))))


def exceptional_tangent(poly):
    """Lower bound on Jacobian rank at a constant-rank lift, omega -> 3 mod 13."""
    entries = list(map(int, cut((x-y)*(y-z)*(z-t)*(t-x)*poly, 4)))
    rows = []
    for turn in range(2):
        matrix = nmod_mat(16, 16, entries, 13)
        left, nl = matrix.transpose().nullspace()
        right, nr = matrix.nullspace()
        assert nl == nr == 10
        for u in range(nl):
            for v in range(nr):
                row = [int(left[i, u])*int(right[j, v]) for i in range(16) for j in range(16)]
                rows.append([row[4*(i % 64)+i//64] for i in range(256)] if turn else row)
        entries = [entries[64*(i % 4)+i//4] for i in range(256)]
    assert nmod_mat(rows, 13).rank() == 181


def check():
    f = 1 - D*x*y*z*t + F
    w = cut((y-z)*(t-x)*f, 3)
    g = w[1::2, 1::2]
    assert (g[2:, 2:]-g[2:, :2]*g[:2, 2:]).applyfunc(expand).is_zero_matrix
    v = Matrix([e*D, -b*h, -b*e, -b*h, e])
    r = v.copy()
    r[2] *= -1
    assert (w[::2, ::2].adjugate()-r*v.T).applyfunc(expand).is_zero_matrix
    u, j = -(b+e)*a+h*d, -h*a+(e-b)*d
    M = Matrix([[e*D*c, u, -b*h*c], [j, -b*e*c, a], [-b*h*c, d, e*c]])
    assert (M.reshape(1, 9)*w).applyfunc(expand).is_zero_matrix
    assert expand(M[::2, ::2].det()+(e*e-b*b)*(e*e-h*h)*c*c) == 0
    T = V*S*S+U*J*J+2*b*e*U*V*c*c
    assert expand(2*M.det()-c*(b*b-e*e)*T) == 0
    assert expand(quadric(M)-S*(b*S+U*J)-e*U*(2*b*b+e*V)*c*c) == 0
    for aa, dd, kernel, value in [(1, -1, 2*U, 4*U), (U-b, U+b, -2*U*D, 4*U*D)]:
        sub = {a: aa, d: dd, c: 0}
        assert expand((d*j-a*u).subs(sub)-kernel) == 0
        assert expand(T.subs(sub)-value) == 0
        assert expand(quadric(M).subs(sub)) == 0
    bad = M.subs({e: b, c: 1, h: -a*a/b**2, d: -b**3/a})
    assert (b*bad-bad[:, 2]*bad[2, :]).applyfunc(expand).is_zero_matrix
    assert expand(bad[0, 2]*bad[2, 2]-bad[1, 2]**2) == 0
    N = Matrix([[0, h*m, -b*h*c], [(e-b)*m, -b*e*c, h*l], [-b*h*c, (b+e)*l, 0]])
    def mod(p):
        return Poly(p, e).rem(Poly(D, e)).is_zero
    assert all(mod(p) for p in N.reshape(1, 9)*cut((y-z)*(t-x)*F, 3))
    assert mod(quadric(N)+2*h*U*m*l-b*b*e*(2*h+e)*c*c)
    assert mod(N.det()+b*h*h*c*(2*h*m*l-b*b*e*c*c))
    o = symbols("o")
    f0 = y*z+z*t+x*y+x*t+(2+o)*y*t+(1-o)*x*z
    for form, possible, extra in [
            (F, [b, h, e+b, e-b, e+h, e-h], [-e, b-e-h, -b+e+h, -2*b]),
            (f0, [1, o, 1+o], [o+2, o, -o-1, 1])]:
        words = Poly((x-y)*(y-z)*(z-t)*(t-x)*form, x, y, z, t)
        for word in permutations(range(4)):
            assert words.coeff_monomial(word) in possible+[-v for v in possible]
        assert [words.coeff_monomial(tuple(map(int, key)))
                for key in ["0303", "1113", "2220", "1122"]] == extra
    exceptional_tangent(f0.subs(o, 3))
    w0 = cut((y-z)*(t-x)*f0, 3)
    H0 = Matrix([[0, o*a, -o*d], [a, (o-1)*d, o*c], [d, c, 0]])
    eq = Poly(o**2+o+1, o)
    assert all(Poly(p, o).rem(eq).is_zero for p in H0.reshape(1, 9)*w0)
    assert Poly(quadric(H0)+o*a*c, o).rem(eq).is_zero
    assert expand(H0.det()-d*o*(o-1)*(a*c+d*d)) == 0
    rr, k = symbols("r k")
    wt = cut((y-z)*(t-x)*(y*z+rr*z*t+rr**3*x*y+rr**2*x*t+k*x*y*z*t), 3)
    assert all(Poly(p, rr).rem(Poly(rr**4-1, rr)).is_zero for p in wt[6, :]-rr**2*wt[2, :])
    # The graph recognizer uses all four edge spaces, independently of the plane equations.
    for torus, triples in [(False, [(0, 1, 0), (1, 0, 2), (3, 5, 4), (2, 1, 0),
                                   (1, -1, 2), (1, 1, 0), (1, 2, 2), (2, 0, 0)]),
                           (True, [(3, 5, 4), (0, 1, 1)])]:
        for B, E, H in triples:
            poly = (F if torus else f).subs({b: B, e: E, h: H})
            tensor = cut((x-y)*(y-z)*(z-t)*(t-x)*poly, 4)
            good = (E*E-B*B)*(E*E-H*H) != 0
            assert (recognize(tensor, as_only=True) is True) == good
    print("PASS: both planes, odd and even blocks, residual equations exceptional tangent rank 181 mod 13 and ten rational tests")


if __name__ == "__main__":
    check()
