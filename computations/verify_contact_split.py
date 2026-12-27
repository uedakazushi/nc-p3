"""Exact flex and Fricke tests for the reducible contacts of the cubic pencil component CP."""
from itertools import combinations
from sympy import Matrix, cancel, eye, rem, resultant, symbols


def flex_vectors():
    z = symbols("z")
    p = []
    for i in range(3):
        for j in range(3):
            v = [1, -z**j, 0]
            p.append(v[-i:]+v[:-i])
    return z, Matrix(p)


def signed_spectra():
    z, p = flex_vectors()
    adj = p.T.subs(z, z**2)
    poly = z*z+z+1

    def reduced(m):
        return m.applyfunc(lambda t: rem(t, poly, z))

    counts = [0]*5
    for i in range(1, 5):
        for f in combinations(range(9), i):
            d = reduced(adj[:, f]*p[f, :]-3*eye(3))
            if not rem(d.det(), poly, z):
                counts[i] += 1
    return counts


def exchange():
    s, r = symbols("s r")
    k = (4*s**3-1)/(3*s)
    num = k/(2*s)+(1+k*s)*s+2*s
    den = (1/(4*s)+2*s**2)*(k*k/(4*s)+k*s+1)
    p = 8*s**6+1
    q = 8*s**6-88*s**3-1
    return tuple(cancel(a) for a in (
        resultant(r**3-1, 2*s**2+r, r)-p,
        resultant(r**3-1, 2*s**2-4*s*r**2-r, r)-q,
        num**2/den-8-4*p*q/(8*s**3+1)**3))
