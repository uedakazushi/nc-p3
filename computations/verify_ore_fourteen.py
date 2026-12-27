"""Pencil ratios on the harmonic locus and its rank sixteen cube-root example."""
from itertools import combinations, product
import sympy as sp


def ratios():
    """Six dual points, with one chosen line outside the original pair."""
    a, b, c = sp.symbols("a b c")
    pts = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    pts.extend((y+z, -x*(y+z), -1) for x, y, z in
               ((a, b, c), (b, c, a), (c, a, b)))

    def det(i, j, k):
        return sp.Matrix([pts[h] for h in (i, j, k)]).det()

    def project(i, j):
        out = [h for h in range(6) if h not in (i, j)]
        rays = [det(i, r, s)/det(j, r, s) for r, s in combinations(out, 2)]
        return [sp.factor(rays[r]/rays[5-r]) for r in range(3)]

    def zero(x):
        assert sp.cancel(x) == 0

    p, q, r = project(0, 2)
    assert project(1, 2) == [p, q, r]
    for x, y, z, ratio in ((a, b, c, p), (b, c, a, q), (c, a, b, r)):
        zero(ratio - (x+y)*(x+z)/(x*(y+z)))
    zero((p-q)*a*b*(a+c)*(b+c) - (a-b)*(a+b)*(a*b-c**2))
    zero((p*q-1)*a*b - (a**2+a*b+b**2))
    f, g, h = project(2, 3)
    zero(f-(a-b)*(a-c)/((a+b)*(a+c)))
    zero(g+b*(a**2-c**2)/(c*(a**2-b**2)))
    zero(g*h-1)
    zero(c*(a**2-b**2)*(a+c)*(f-g) - (a-c)*(a**2+b*c)*(b+c))
    zero(c*(a+b)**2*(f*g-1) + (a**2+b*c)*(b+c))
    zero(c*(a**2-b**2)*(g+1) - (c-b)*(a**2+b*c))
    def ray(i, j, k, l):
        return det(i, k, l)/det(j, k, l)

    def verify(m, n, pairs, expected):
        values = [ray(m, n, *pair) for pair in pairs]
        for x, y in zip(values, expected, strict=True):
            zero(x-y)
        x, y, u, v, t = values
        k = sp.factor(u/x)
        return k, sp.factor(v/y), sp.factor(-x/y), sp.factor(
            -k*(t-x)*(t-y)/((t-u)*(t-v)))

    k, k1, mu, lam = verify(2, 3, [(0, 4), (1, 5), (1, 4), (0, 5), (0, 1)],
        [b*(a+c)/(c*(a-b)), -(a+b)/(a-c), -(a+c)/(a-b), c*(a+b)/(b*(a-c)), -1])
    zero(k+c/b)
    zero(k-k1)
    zero(lam-1)
    k, k1, mu, lam = verify(0, 2, [(1, 3), (4, 5), (3, 5), (1, 4), (1, 5)],
        [1/(b+c), a/((a+b)*(a+c)), b/((a+b)*(b+c)), 1/(a+c), 1/(a+b)])

    def at_cube_root(expr):
        num, den = sp.cancel(expr.subs(b, 1)).as_numer_denom()
        assert sp.rem(num, a*a+a+1, a) == 0
        assert sp.rem(den, a*a+a+1, a) != 0

    at_cube_root(k+a)
    at_cube_root(k1+a)
    at_cube_root(mu-a*(a+c)/(1+c))
    at_cube_root(lam-a*(a-c)/(1-c))
    return [p, q, r], [f, g, h]


def count(modulus):
    """Point count for y^2 = t(t^2-1)(t^2-3)(t^2-6), in F_13^n."""
    p, n = 13, len(modulus)
    assert 1 <= n <= 3
    if n > 1:
        assert all((x**n + sum(d*x**i for i, d in enumerate(modulus))) % p
                   for x in range(p))
    field = list(product(range(p), repeat=n))
    zero = (0,) * n

    def times(x, y):
        out = [0]*(2*n-1)
        for i, u in enumerate(x):
            for j, v in enumerate(y):
                out[i+j] += u*v
        for k in range(len(out)-1, n-1, -1):
            for j, d in enumerate(modulus):
                out[k-n+j] -= d*out[k]
        return tuple(v % p for v in out[:n])

    def sub(x, d):
        return ((x[0]-d) % p,) + x[1:]

    sq = {t: times(t, t) for t in field}
    values = set(sq.values())
    assert len(values)*2 == 1 + p**n

    def chi(x):
        return 0 if x == zero else 1 if x in values else -1

    trace = -sum(chi(t)*chi(sub(u, 1))*chi(sub(u, 3))*chi(sub(u, 6))
                 for t, u in sq.items())
    if n == 1:
        assert -sum(chi(t)*chi(sub(u, 1)) for t, u in sq.items()) == 6
    return p**n + 1 - trace


def certificate():
    points = [count(m) for m in ((0,), (1, 3), (1, 0, 4))]
    a, b, c = (13**(r+1)+1-v for r, v in enumerate(points))
    e2, r2 = divmod(a*a-b, 2)
    e3, r3 = divmod(a**3-3*a*b+2*c, 6)
    assert r2 == r3 == 0
    coeffs = [1, -a, e2, -e3, 13*e2, -169*a, 13**3]
    assert all(d % 3 == 1 for d in coeffs)
    assert {3**i % 7 for i in range(6)} == set(range(1, 7))
    return points, coeffs


if __name__ == "__main__":
    print(ratios())
    print(certificate())
