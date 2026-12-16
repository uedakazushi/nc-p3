"""Long-site determinant on the complete intersection, in characteristic zero."""
from functools import lru_cache
from itertools import product

from flint import fmpz_mpoly_ctx
import sympy as s

from verify_long_site_square import a, t, pencil, inputs

# Introduce the common value c. The three leading monomials are coprime.
names = [*a, t, s.Symbol("c")]
order = [5, 7, 4] + [i for i in range(17) if i not in (5, 7, 4)]
ring = fmpz_mpoly_ctx.get(tuple(str(names[i]) for i in order))
z = [ring.gen(order.index(i)) for i in range(17)]
T, c = z[-2:]
relations = [
    z[0]*z[5] - z[3]*z[8] - c,
    z[10]*z[7] + T*z[11]*(z[10]-z[2]) - c,
    z[4]*z[14] - z[13]*z[6] - T*c,
]


def normal(p):
    for f in relations:
        p = p % f
    return p


def convert(u):
    return ring.from_dict({tuple(m[i] for i in order): int(y)
                           for m, y in s.Poly(u.expand(), *names, domain=s.ZZ).terms()})


def determinant(M):
    """Expand t^2 M by the last row. Keep normal forms at each subset."""
    H = [[convert(t**2*u) for u in row] for row in M.tolist()]
    sizes = [sum(bool(x) for x in row) for row in H]
    inversions = sum(x > y for i, x in enumerate(sizes) for y in sizes[i+1:])
    H.sort(key=lambda row: sum(bool(x) for x in row))

    @lru_cache(None)
    def minor(mask):
        if not mask:
            return ring.constant(1)
        n = mask.bit_count()
        row = H[n-1]
        value = ring.constant(0)
        sign = (-1)**(n+1)
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            entry = row[bit.bit_length()-1]
            if entry:
                value += sign * entry * minor(mask ^ bit)
            sign = -sign
            remaining -= bit
        return normal(value)

    value = (-1)**inversions * minor((1 << M.rows)-1)
    minor.cache_clear()
    return value


def coeff(f, i):
    for j in range(i):
        f = f.derivative("a1") / (j+1)
    return f.subs({"a1": 0})


def sextic(M):
    v = determinant(M)
    w = v / (512*T**19*c**2*(1-T**2))
    r = T**3*c**2
    b = coeff(w, 3) / (2*r)
    g = (coeff(w, 2)-normal(b*b)) / (2*r)
    P = r*z[1]**2 + b*z[1] + g
    assert len(P) == 252 and normal(P*P) == w
    assert all(sum(m[:15])+2*m[-1] == 6 for m in P.monoms())
    center = ["a1", "a9", "a12"]
    h = [[P.derivative(i).derivative(j) for i in center] for j in center]
    d = 4*T**2*c*(z[3]*z[8]+c)
    assert h == [[2*r, -2*T**2*c**2, -2*r],
                 [-2*T**2*c**2, 0, d], [-2*r, d, 0]]
    print("PASS: determinant, sextic and center Hessian", flush=True)
    return P


def ranks(M, P):
    """Four bordered minors and specializations over the entire punctured line."""
    for i, j in product([14, 15], repeat=2):
        A = determinant(M.minor_submatrix(i, j))
        for n in reversed(range(2, A.degrees()[order.index(1)]+1)):
            q = coeff(A, n) / (T**3*c**2)
            A -= normal(q*z[1]**(n-2)*P)
        assert not A

    def sample(H, common, solve, exponent):
        m = {j: (j+2)**exponent + exponent-1 for j in range(15)}
        m[0] = m[10] = m[14] = 1
        m[16] = common
        m[5] = m[3]*m[8]+common
        m[7] = common-T*(1-m[2])*m[11]
        m[4] = common*T+m[6]*m[13]
        m[15] = T
        if solve:
            m[9] = z[9]
        args = [m[i]+0*T for i in order]
        assert not any(f.compose(*args) for f in relations)
        A = H.compose(*args)
        if not solve:
            return A
        Q = P.compose(*args)
        assert Q.degrees()[order.index(9)] == 1
        return A.resultant(Q, "a9") * Q.derivative("a9")

    upper = determinant(M[:15, :15])
    lower = determinant(M[:14, :14])
    for H, common, solve in [(upper, 0, False), (lower, 1, True), (lower, 0, True)]:
        v, w = (sample(H, common, solve, j) for j in (1, 2))
        assert len(v.gcd(w)) == 1
    print("PASS: four bordered minors and ranks 15, 14, 14 for all t != 0", flush=True)


u = s.symbols("u:12")
p, q, r, d, j, k, x, h, y, l, v, w = u
V, S = w*r-v*d, p*k-q*j
G1, H1 = d*v*x+V*h, l*S+q*j*y
G2, H2 = t*G1-x*V, t*y*S-H1
factors = [[j, y-l, t*y+y-l, G1, G2], [k, l, t*y-l, G1, G2],
           [v, x-h, t*(x-h)+x, H1, H2], [w, h, t*h-x, H1, H2]]


def boundary(P):
    A, B, C = [s.Matrix(u[i:i+2])*s.Matrix(u[i+2:i+4]).T for i in range(0, 12, 4)]
    sub = dict(zip([a[i] for i in (0, 3, 8, 5, 10, 2, 11, 7, 14, 13, 6, 4)],
                   [*A, B[0], B[1], B[2]/t, B[3]-B[2], *C]))
    f = s.sympify(str(P.subs({"c": 0})), locals={str(b): b for b in names}).xreplace(sub).expand()
    for b, term in zip([a[1], a[9], a[12]], [t**2*x*y*S*V, -2*t**2*y*S*G1, -2*t*x*V*H1]):
        assert (f.diff(b)-p*q*r*d*term).expand() == 0
    for i, row in enumerate(factors):
        assert (f.subs(u[i], 0)-[q**2, -p**2, -d**2, -r**2][i]*row[0]*s.prod(row)).expand() == 0
    zeros = {x: 0, y: 0, k: q*j/p, w: v*d/r}
    for b, e, term in [
        (x, y, t*h**2*l**2*S**2*V**2),
        (x, k, t*q**2*y**2*V**2*(p**2*r*d+j**2*h**2)),
        (y, w, t*d**2*x**2*S**2*(t*p*q*r**2+v**2*l**2)),
        (x, w, 0), (y, k, 0), (k, w, 0),
    ]:
        assert s.cancel(f.subs({b: zeros[b], e: zeros[e]})-term) == 0
    print("PASS: all restrictions on the three rank-one matrices", flush=True)
    return sub


def exact_rank(H):
    """Fraction-free elimination in the rank-one parameters."""
    var = [*u, a[1], a[9], a[12], t]
    R = fmpz_mpoly_ctx.get(tuple(map(str, var)))
    rows = [[R.from_dict({m: int(c) for m, c in s.Poly((z*t**3).expand(), *var, domain=s.ZZ).terms()})
             for z in row] for row in H.tolist()]
    prev = R.constant(1)
    for n in range(16):
        if not any(any(row) for row in rows):
            return n
        _, i, j = min((len(z), i, j) for i, row in enumerate(rows) for j, z in enumerate(row) if z)
        pivot = rows.pop(i)
        lead = pivot.pop(j)
        for i, row in enumerate(rows):
            f = row.pop(j)
            rows[i] = [(lead*b-f*a)/prev for b, a in zip(row, pivot)]
        prev = lead
    return 16


def cases():
    for i, row in enumerate(factors):
        for b, f in enumerate(row):
            g = [j, k, v, w][i] if b == 0 else ([l, l, h, h][i] if b <= 2 else [w, w, k, k][i])
            yield {u[i]: 0, g: s.solve(f, g)[0]}, 10 if b == 0 else 12
    yield {x: 0, w: v*d/r}, 12
    yield {y: 0, k: q*j/p}, 12
    yield {k: q*j/p, w: v*d/r}, 12


def test_cases(M, sub):
    for changes, bound in cases():
        N = M.xreplace(sub).subs(changes)
        if bound == 10:
            assert exact_rank(N) == 10
        gcd = s.S.Zero
        for n in (1, 2):
            mv = {b: s.Integer((i+2)**n+n-1) for i, b in enumerate([*u, a[1], a[9], a[12]])}
            H = N.xreplace(mv).applyfunc(s.cancel)
            den = s.lcm([s.denom(z) for z in [*H, *(s.cancel(s.sympify(e).xreplace(mv)) for e in changes.values())]])
            A = (H*den).applyfunc(s.cancel)
            for z0 in A:
                s.Poly(z0, t, domain=s.QQ)
            N0 = A.subs(t, 19)
            I, J = N0.T.rref()[1], N0.rref()[1]
            assert len(I) == len(J) >= bound
            gcd = s.gcd(gcd, A.extract(I, J).det(method="domain-ge")*den)
            if n == 1:
                for sign in [1, -1]:
                    assert den.subs(t, sign) != 0 and A.subs(t, sign).rank() >= bound
        assert gcd != 0 and all(f in (t, t-1, t+1) for f, _ in s.factor_list(gcd)[1])
    print("PASS: four rank-ten cones and nineteen exclusions at every nonzero ratio")


def polar():
    _, D, R, _, _ = inputs()
    for (i, j), expected in [
        ((1, 2), a[11]*a[13]), ((2, 4), a[10]*a[13]), ((1, 8), -a[11]*a[14])
    ]:
        derivative = (D[i]*R[j]-D[j]*R[i]).diff(a[1])
        assert s.cancel(derivative-2*t*expected) == 0
    print("PASS: polar derivatives on the four cones")


if __name__ == "__main__":
    assert __debug__
    M, F, G = pencil()
    assert normal(convert(F)) == normal(convert(G*t)) == 0
    P = sextic(M)
    ranks(M, P)
    test_cases(M, boundary(P))
    polar()
