"""Exact signed Hesse evaluations and residual divisors on the quotient line."""
from sympy import cancel, discriminant, rem, resultant, symbols


def signed_values():
    s, w = symbols("s w")
    for e in range(3):
        r = w**e
        a = (1, 1, -2*s)
        b = (2*r**2, -2*r**2, 0)
        c = (-1-2*s*r**2, -1-2*s*r**2, 2*(r-s))
        for i in range(3):
            j, k = (i+1) % 3, (i+2) % 3
            for d in range(3):
                t = w**d
                value = a[i]-t**2*a[j]+s*(b[i]+t**2*b[j])+t*b[k]
                sign = -1 if (d != 0 if i == 0 else d == i*e % 3) else 1
                yield rem(value-sign*(c[i]-t**2*c[j]), w*w+w+1, w)


def quotient():
    z, s = symbols("z s")
    k = (4*s**3-1)/(3*s)
    p = 4*s*(1-s)*z**2+(4*s**2+2)*z+1+2*s
    a, b = 2*s**2+2*s-1, (2*s**2+1)*(2*s**2-4*s-1)
    m, n = 8*s**6+20*s**3-1, (8*s**6+1)*(8*s**6-88*s**3-1)
    return tuple(cancel(v) for v in (
        p+(1+z)*(4*s**2*z-1)-(4*s*z+1)*(z+2*s),
        discriminant(p, z)-4*a*a, p.subs(z, s)+b,
        k*k*p.subs(z, 1/k)-(8*s**3+1)*a*a/(9*s*s),
        resultant(z**3-s**3, a.subs(s, z), z)-m,
        resultant(z**3-s**3, b.subs(s, z), z)-n,
        m*m-n-2*(8*s**3+1)**3, int(discriminant(m*n, s) == 0)))
