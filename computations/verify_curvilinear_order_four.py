"""One point of length twenty. Exact exclusion of an order-four symmetry."""
from itertools import product

from sympy import Matrix, Poly, QQ, Rational, cancel, expand, fraction, gcd, resultant, symbols


def blocks():
    """Check the two overlapping weight splittings, including the signs."""
    l, u, s, x = [symbols(a + ':4') for a in 'lusx']
    values = {}
    for j in range(4):
        b = (-1)**j
        matrices = [
            Matrix([0, 1, b, -1]) * Matrix([[1, -1, 1, -1]]),
            Matrix([1, -1, 1, -1]) * Matrix([[0, 1, b, -1]]),
            Matrix([[u[j], l[j], b, 0], [1, x[j], x[j-1], 1],
                    [0, -b, l[(j+1) % 4], u[j-1]],
                    [s[j], -1, -1, s[(j+1) % 4]]]),
        ]
        for r, mat in enumerate(matrices):
            for p, q in product(range(4), repeat=2):
                word = (p, (r-p) % 4, q, (1-r-q) % 4)
                key = word[-j:] + word[:-j]
                assert values.setdefault(key, mat[p, q]) == mat[p, q]
    assert len(values) == 64


def convolution(a, b, n):
    return sum(a[j] * b[n-j] for j in range(n+1))


def coefficients(c, d, m, t):
    ell, r = m*c*d-2*c-d, m*c*d-2*d-c
    s = -1-m*d*t
    eq = s*ell-d*t+1
    other = (-1-m*c*t)*r-c*t+1
    assert expand(eq-other-(c-d)*(1+t*(c*m-1)*(d*m-1))) == 0
    X, V, U, Y, Z = [[v] for v in [1, -1, -d, r+d, c*(m*d-1)]]
    out = []
    for n in range(1, 4):
        X.append(expand(-convolution(U, Y, n-1)+convolution(Z, V, n-1)))
        V.append(expand(-X[n]-s*convolution(Z, Y, n-1)))
        U.append(expand(-d*(X[n]+t*convolution(Z, Y, n-1))))
        Y.append(expand(-r*V[n]-convolution(U, X, n)))
        Z.append(expand(c*(V[n]-m*convolution(U, X, n))))
        out.append(expand(Y[n]+convolution(U, V, n)-convolution(Z, X, n)))
    return eq, other, out


def main():
    blocks()
    c, d, m, t, x, y = symbols('C D m T x y')
    eq, other, out = coefficients(c, d, m, t)
    cases = [
        ([{m: 0, t: -1}, {c: -d-Rational(1, 2)}], None, d, 1),
        ([{m: 0, c: d}, {t: 3+1/d}], None, d, d**2),
        ([{c: d}, {d: (y+1)/m}, {m: t*y**3-2*t*y-t+y**2-y-2}],
         t, y, y**2*(y-1)**2),
        ([{c: (x+1)/m, d: (y+1)/m, t: -1/(x*y)},
          {m: (x*y-1)*(x*y-x-y-1)/(x*y)}], x, y, (y+1)**6),
    ]
    for steps, eliminate, var, expected in cases:
        def specialize(h):
            for step in steps:
                h = cancel(h.subs(step))
            return h

        assert specialize(eq) == specialize(other) == 0
        polys = []
        for n, h in enumerate(out, 1):
            num, _ = fraction(specialize(h))
            if eliminate == x:
                num = cancel(num/(x*y)**(n+2))
                assert num.is_polynomial(x, y)
            polys.append(num)
        if eliminate == t:
            assert polys[0].subs(y, 0) != 0
            assert expand(polys[0].subs(y, 1)) == -t-1
        if eliminate is not None:
            polys = [resultant(polys[0], f, eliminate) for f in polys[1:]]
        a, b = (Poly(p, var, domain=QQ) for p in polys[:2])
        common = gcd(a, b).monic()
        assert common == Poly(expected, var, domain=QQ), common
        print(eliminate, var, common.as_expr())


if __name__ == '__main__':
    main()
