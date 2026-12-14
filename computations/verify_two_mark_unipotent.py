"""Two unipotent products with independent fixed lines, in characteristic zero.

Sparse Gaussian elimination over Q(a,b,c,d,e,f,x,y,L,w,h,p,q,t,M). Every
polynomial is stored over Z, every quotient as a pair. For pointwise lower
bounds we check a *whole minor*, including its denominator after cancellation.
"""
from flint import fmpz_mpoly_ctx
from sympy import Matrix, Poly, cancel, diag, eye, symbols
from verify_two_mark_one_line import odd_matrix

params = symbols("a b c d e f x y L w h p q t M")
a, b, c, d, e, f, x, y, L, w, h, p, q, t, M = params
ctx = fmpz_mpoly_ctx.get(tuple(map(str, params)))
one = ctx.constant(1)


def pair(expr):
    def convert(poly):
        return ctx.from_dict({k: int(v) for k, v in Poly(poly, params, domain="ZZ").terms()})
    num, den = cancel(expr).as_numer_denom()
    return convert(num), convert(den)


def reduced(num, den):
    assert den
    if not num:
        return None
    gcd = num.gcd(den)
    return num / gcd, den / gcd


def multiply(left, right):
    u, v = left
    z, w0 = right
    return reduced(u*z, v*w0)


def subtract(left, right):
    z, w0 = right
    if not left:
        return -z, w0
    u, v = left
    return reduced(u*w0-v*z, v*w0)


def eliminate(H, prefer=()):
    """Return generic rank and the corresponding pivot minor up to sign for rank < 32."""
    entries = {(i, j): pair(H[i, j]) for i in range(32) for j in range(32) if H[i, j]}
    entries = {ij: value for ij, value in entries.items() if value[0]}
    minor = one, one
    for z in range(32):
        if not entries:
            return z, minor
        rows = [sum(k == i for k, l in entries) for i in range(32)]
        cols = [sum(l == j for k, l in entries) for j in range(32)]

        def cost(ij):
            i, j = ij
            num, den = entries[ij]
            extra = bool(prefer) and any(str(fac) not in prefer for fac, _ in num.factor()[1])
            size = len(num) + len(den)
            return extra, (rows[i]-1)*(cols[j]-1)*size**2, size, i, j

        i, j = min(entries, key=cost)
        num, den = entries[i, j]
        sign = (-1)**(sum(r > 0 for r in rows[:i]) + sum(r > 0 for r in cols[:j]))
        minor = multiply(minor, (sign*num, den))
        for k in range(32):
            if k == i or (k, j) not in entries:
                continue
            mult = multiply(entries[k, j], (den, num))
            for l in range(32):
                if l == j or (i, l) not in entries:
                    continue
                val = subtract(entries.get((k, l)), multiply(mult, entries[i, l]))
                if val:
                    entries[k, l] = val
                else:
                    entries.pop((k, l), None)
        entries = {(k, l): val for (k, l), val in entries.items() if k != i and l != j}
    return 32, minor


def matrix(H, delta, same=False):
    mu = L + H*delta
    A, C = Matrix([[a, 1], [b, H]]), Matrix([[c, d], [e, f]])
    B = (A.inv()*Matrix([[L, delta], [0, mu]])).applyfunc(cancel)
    D = x*C + y*eye(2)
    u = Matrix([[0, 1], [0, 0]])
    v = Matrix([[delta/mu, p], [0, 0]])
    r, s = diag(0, 1), Matrix([[q, b*delta/L], [0, 0]])
    if same:
        r, s, v = t*u, diag(delta*b/(L*t), 0), diag(delta/mu, 0)
    g, j = u*A, v*C
    m, i = -C.inv()*g*B, -A.inv()*j*D
    h0, l = B.inv()*r.T, (B*A).T*s*D
    f0, k = -C.T*l.T*A.inv(), -D.inv()*r
    for residual in (u*v, r*s, u*A*B*v, r*(B*A).T*s, k*l-m*j):
        assert all(cancel(value) == 0 for value in residual)
    return odd_matrix(A, B, C, D, C*D, diag(L, mu), g, h0, i, j, k, l, f0, m)


def unit_minor(H, allowed, prefer):
    rank, minor = eliminate(H, prefer)
    assert rank == 24
    # Independent of pivot choices. Intermediate pivots may have other zeros.
    unit = one
    for factor in allowed:
        num, den = pair(factor)
        unit *= num*den
    assert unit
    for poly in minor:
        while not poly.is_constant():
            common = poly.gcd(unit)
            assert not common.is_constant(), (poly.factor(), allowed)
            poly = poly/common
        assert poly


def scalar_boundary(H0, delta, mu):
    H = matrix(H0, delta).subs(x, 0)
    solve = f - e*mu*p/delta + d*L*q/(b*delta)
    K = H.subs(c, solve)
    T = b*delta*f + d*L*q
    base = [a*H0-b, b, y, L, mu, delta]
    prefer = {"a - b", "b", "y", "L", "M", "L - M", "w"}
    unit_minor(K, base + [d, e, T, solve*f-d*e], prefer | {"d", "e"})
    unit_minor(K.subs(f, -d*L*q/(b*delta)), base + [d, e, b*delta**2-L*mu*p*q],
               prefer | {"d", "e"})
    for entry, other, var in [(d, e, p), (e, d, q)]:
        lower = K.subs(entry, 0)
        units = base + [other, f, solve.subs(entry, 0)]
        unit_minor(lower, units + [var], prefer | {str(other)})
        unit_minor(lower.subs(var, 0), base + [other, f], prefer | {str(other), "f"})
    same = matrix(H0, delta, True).subs(x, 0)
    unit_minor(same, base + [t, d, e, c*f-d*e], prefer | {"d", "e", "t"})
    print("PASS: seven scalar-boundary charts with h =", H0)


def verify():
    H = matrix(h, w)
    mu = L+h*w
    rank, (num, den) = eliminate(H)
    assert rank == 32
    C = Matrix([[c, d], [e, f]])
    D = x*C + y*eye(2)
    z = b*w*(c-f) + b*e*mu*p - d*L*q
    expected = one, one
    for factor, power in [(L, 2), (C.det(), 2), (D.det(), 2), (x, 4),
                          (z, 8), (mu, -2), (a*h-b, -4)]:
        u0, v0 = pair(factor)
        if power < 0:
            u0, v0 = v0, u0
        expected = multiply(expected, (u0**abs(power), v0**abs(power)))
    assert num*expected[1] == den*expected[0]
    assert eliminate(H.subs(c, f-e*mu*p/w+d*L*q/(b*w)))[0] == 24
    assert eliminate(H.subs(x, 0))[0] == 28
    print("PASS: full determinant and two generic ranks 24, 28")
    scalar_boundary(0, w, L)
    scalar_boundary(1, M-L, M)


if __name__ == "__main__":
    verify()
