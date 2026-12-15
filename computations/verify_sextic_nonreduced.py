"""PBW constraints on all nonprojective, nonsimple length-four identifications."""
import sympy as s

x, t, z = s.symbols("x t z")
a, b, c, d, e, f = s.symbols("a b c d e f")
charts = {
    211: [(2, [1, x], [1, t*x]), (1, [1, 1], [1, 1]), (1, [1, -1], [1, -1])],
    22: [(2, [1, x], [1, x]), (2, [x, 1], [t*x, 1])],
    31: [(3, [1, x], [1, x+x**2]), (1, [0, 1], [0, 1])],
    4: [(4, [1, x], [1, x+x**3])],
}
consequences = {
    211: [a*(b-c), a*(c-1)**2, (b-1)*(c-1)],
    22: [a*c, (b-1)**2],
    31: [a*a+b*(c-1), a*(c-1), b*(c-1)**2],
    4: [a*a, a*c-b*b],
}


def matrix(chart, values):
    # Evaluate bilinear forms in the basis of truncated powers on each factor.
    F = s.Matrix([[s.expand(v[j//2]*u[j%2]).coeff(x, i) for j in range(4)]
                  for length, v, u in chart for i in range(length)])
    blocks = []
    for length, _, _ in chart:
        blocks.append(s.Matrix(length, length,
                               lambda i, j: values[i-j] if i >= j else 0))
        values = values[length:]
    return (F.inv()*s.diag(*blocks)*F).T.applyfunc(s.factor)


def overlap(P, Q):
    def rows(M):
        return [M[j::2, ::2]+x*M[j::2, 1::2] for j in range(2)]
    A, B = rows(P)
    C, D = rows(Q)
    for h in A*D-B*C:
        for i in range(3):
            num, den = s.fraction(s.factor(s.expand(h).coeff(x, i)))
            assert s.cancel(den.subs(t, 2)) != 0
            assert s.cancel(den).free_symbols <= {t}
            assert all(root in (0, 1) for root in s.Poly(den, t).all_roots())
            yield num


def check(kind, chart):
    M = matrix(chart, [1, a, b, c])
    L = matrix(chart, [1, d, e, f])
    swap = s.eye(4)[:, [0, 2, 1, 3]]
    eqs = [*overlap(M, L), *overlap(swap*L*swap, swap*M*swap)]
    if kind in (22, 211):
        eqs.append(z*t*(t-1)-1)
    basis = s.groebner(eqs, z, d, e, f, a, b, c, t, domain=s.QQ)
    for h in [d-a, e-b, f-c] + consequences[kind]:
        assert basis.reduce(h)[1] == 0
    print("PASS", kind, "over QQ, including all admissible slopes")


if __name__ == "__main__":
    for kind, chart in charts.items():
        check(kind, chart)
