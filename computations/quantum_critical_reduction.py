"""Quadratic character sums for the elliptic K3 after exchanging projections."""
from flint import fmpz_poly, fq_default_ctx
from sympy import Poly, factor, primitive_root, symbols

class Field:
    """Powers of a primitive element, with q-1 reserved for zero."""

    def __init__(self, p, d):
        self.p = p
        self.q = q = p**d
        self.zero = n = q-1
        if d == 1:
            g = int(primitive_root(p))
            powers = [pow(g, j, p) for j in range(n)]
        else:
            poly = fq_default_ctx(p, d).modulus()
            shifts = [[(-int(poly[i])*h) % p for i in range(d)] for h in range(p)]
            v = [1]+[0]*(d-1)
            powers = []
            for _ in range(n):
                a = 0
                for u in reversed(v):
                    a = a*p+u
                powers.append(a)
                h = shifts[v[-1]]
                v = [h[0]] + [(v[i-1]+h[i]) % p for i in range(1, d)]
        logs = [n]*q
        for j, a in enumerate(powers):
            logs[a] = j
        assert logs[0] == n and logs.count(n) == 1 and logs[1] == 0
        self.logs = logs
        self.one_plus = [logs[a+1-p if a%p == p-1 else a+1] for a in powers]
        self.character = [1, -1]*(n//2)+[0]

    def add(self, a, b):
        n = self.zero
        if a == n:
            return b
        if b == n:
            return a
        k = self.one_plus[(a-b) % n]
        return (k+b) % n if k != n else n

    def mul(self, a, b):
        n = self.zero
        return (a+b) % n if a != n and b != n else n

    def integer(self, a):
        return self.logs[a % self.p]


def cubics(field):
    """Yield U,V after translating x to remove the quadratic term."""
    add, mul, integer = field.add, field.mul, field.integer
    p = field.p
    kappa = integer(-2**18*pow(13, -6, p))
    inv = integer(pow(3, -1, p))
    for r in range(field.q):
        a = add(0, mul(r, add(integer(20), mul(integer(-8), r))))
        b = add(0, r)
        l = mul(mul(r, b), mul(b, b))
        i = mul(a, inv)
        b = mul(integer(16), l)
        u = add(b, mul(integer(-1), mul(a, i)))
        v = add(mul(kappa, mul(l, l)),
                mul(i, add(mul(integer(-1), b), mul(integer(2), mul(i, i)))))
        yield u, v


def direct(field, u, v):
    add, mul, chi = field.add, field.mul, field.character
    return sum(chi[add(mul(x, add(mul(x, x), u)), v)] for x in range(field.q))


def trace(field):
    """Sum chi(x^3+Ux+V) over x and the base by integer convolution."""
    n, chi = field.zero, field.character
    coeff = [0]*n
    total = 0
    for u, v in cubics(field):
        if u == n or v == n:
            total += direct(field, u, v)
        else:
            h = (v-u) % n
            j = (u-2*h) % n
            total += chi[h]*(chi[n//2]+chi[j])
            coeff[-j] += chi[h]*chi[j]
    w = [0]*n
    for i, a in enumerate(field.one_plus):
        if a != n:
            w[(3*i-a) % n] += chi[a]
    prod = fmpz_poly(w)*fmpz_poly(coeff)
    return total + sum(int(v)*chi[field.one_plus[i % n]] for i, v in enumerate(prod))


X = symbols("X")


def newton(traces):
    c = [1]
    for i in range(1, len(traces)+1):
        v = -sum(a*b for a, b in zip(c[::-1], traces))
        assert v % i == 0
        c.append(v//i)
    return c


def remainder_traces(p, sums):
    """Remove one quadratic character and a signed permutation minus a line."""
    assert p in (19, 23)
    eps = [-1, 1, 1 if p == 19 else -1]
    return [s-sum((p*a)**i for a in eps) for i, s in enumerate(sums, 1)]


def quintic(p, sums):
    """Unnormalized Frobenius polynomial on the rank five complement."""
    c = newton(remainder_traces(p, sums))
    assert len(c) == 4 and c[2] and abs(c[3]) == abs(p*c[2])
    sign = c[3]//(p*c[2])
    return Poly.from_list(c+[sign*p**3*c[1], sign*p**5], gens=X)


def quartic(p, sums):
    f = quintic(p, sums)
    q = f.exquo(Poly(X+p, X))
    return Poly(q.as_expr().subs(X, p*X)/p**3, X)


def good(p):
    if __package__:
        from .quantum_critical_elliptic import modulo_residual
    else:
        from quantum_critical_elliptic import modulo_residual
    d = modulo_residual(p)
    return p > 3 and d.is_sqf and d.eval(-1)*d.eval(0) % p != 0


def certificate(p):
    assert good(p)
    sums = [trace(Field(p, d)) for d in (1, 2, 3)]
    f = quartic(p, sums)
    return sums, remainder_traces(p, sums), f, factor(f.eval(1)*f.eval(-1))


if __name__ == "__main__":
    for prime in 19, 23:
        print(prime, certificate(prime))
