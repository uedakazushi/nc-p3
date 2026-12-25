"""A transverse and disjoint specialization of the marked octics."""
from functools import lru_cache

import sympy as sp
from septic_three_torelli import Y, d, extension_form, v

p = 101
u = sp.Symbol("u")


@lru_cache(None)
def coefficients(a):
    b, c = [i-a for i in (0, 1, 5) if i != a]
    r = b+c
    q = r*r*pow(b*c, -1, p) % p
    form = extension_form().subs({d: q, Y: (Y-a)*pow(r, -1, p)})
    poly = sp.Poly(form, Y, v, modulus=p).as_expr()
    return [poly.coeff(Y, i) for i in range(4)]


def certificate(j):
    f = coefficients(0)
    g = [e.subs(v, u) for e in coefficients(j)]

    def minor(i, k):
        det = sp.Poly(f[i]*g[k]-f[k]*g[i], u, v, modulus=p)
        if j == 0:
            det = det.exquo(sp.Poly(v-u, u, v, modulus=p))
        return det

    r = minor(0, 1).resultant(minor(2, 3))
    s = minor(0, 2).resultant(minor(1, 3))
    return r.degree(), s.degree(), r.gcd(s).as_expr()


def infinity(j):
    return [a.coeff(v, 8) for a in coefficients(j)]


if __name__ == "__main__":
    for j in (0, 1):
        print("mark", j, "at infinity", infinity(j), "degrees and gcd", certificate(j))
